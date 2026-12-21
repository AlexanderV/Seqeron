using NUnit.Framework;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R19c (F1651, F1652, F1650): the MCP wrapper of the Pebble run takes the read categories -long (4), -longPaired (5), -reference (6) and the other short categories in <c>readFiles</c> as the whole read set in command-line
/// order, decodes bzip2 <c>-fmtAuto</c> files and exposes the bzip2 fork flush of the packaged velveth; the bindings delegate to the core (oracles: real velveth / velvetg 1.2.10, velvet_r19c_real_oracle.py).
/// </summary>
[TestFixture]
public class VelvetR19cToolsTests
{
    private const string Genome = "ATATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGCTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCTATGGTAATCTAGTTGCAATGTCACAACCGCTTCCTGTGCGAGCGTCAATCCCTGCTGCGAATGGCTGCTATTCCCGGGGACACTTTGCTAATCGTAAGTGGGCGTCCCGACAGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGTTAGCCATGATGTCTCATATTTCGTCGATACGCCTTCGGGTGGTTGACCGCAAGGTTCAAGTTGCTTCAGGGGAGACCGCGTTGGACCCTCTTCCTCGTTCTGATGCCTGCCATTGCAGCAAAAGCCAGTTGAGTAAATCGCAGACTGAGCCTGTTCGACCACAGCTCGTCGTGCGGGTGTCTTAATGTTATTAACATGTGATCCTCTCTCCGGAGGAATTATATATTGCAGGCGGGCACGAACTAGTCGAATAAACC";

    /// <summary>The three long reads of Genome (positions 0, 150, 300, length 200) as FASTA, compressed by the real bzip2.</summary>
    private const string LongReadsBzip2 = "QlpoOTFBWSZTWTH3rQwAAAfPAEAQcAEogAQAAAQwAYwADTCj0poQDTTQJTyUpAaBTpNt9m5c74ErWGiUgY04cLkjWfDfBPa7Ik52Lxd70vqDbUYrtfHz7yGaZmM2spJRttsL1sjJaS1oy1EK4IixcUZKeips621DOlMimkeSQiEXbYuYntFlHpuhsXFMi8m3O1MmXWrp+ejytUnmjGFM4o24smtqIeNCbksaHGcmS5WLFsYYsENsxc1q5ikiNnbtiNroctI7aEoxRLRsDaKXFyZHsKIuts6Zl6K5dcbzjA3h/u/xdyRThQkDH3rQwA==";

    private static string B(string s) => Convert.ToBase64String(Encoding.ASCII.GetBytes(s));

    private static List<string> Shorts()
    {
        var reads = new List<string>();
        for (int p = 0; p + 40 <= Genome.Length; p += 3)
            reads.Add(Genome.Substring(p, 40));
        return reads;
    }

    private static string Fasta(IEnumerable<string> seqs, string prefix) => string.Concat(seqs.Select((s, i) => $">{prefix}{i}\n{s}\n"));

    private static string[] LongReads() => [Genome[..200], Genome.Substring(150, 200), Genome.Substring(300, 200)];

    [Test]
    public void ReadFiles_ReferenceShortAndLong_DelegateToTheCoreInCommandLineOrder()
    {
        var shorts = Shorts();
        var viaFiles = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, readFiles:
        [
            new VelvetReadFileDto(B(Fasta([Genome[..400]], "ref")), "fasta", 6),
            new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0),
            new VelvetReadFileDto(B(Fasta(LongReads(), "l")), "fasta", 4),
        ]);
        var viaParameters = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, extraReads: shorts.ToArray(), longReads: LongReads(), references: [Genome[..400]]);
        Assert.That(viaFiles.Contigs, Is.EqualTo(viaParameters.Contigs));
        Assert.That(viaFiles.ContigCount, Is.GreaterThan(0));
    }

    [Test]
    public void ReadFiles_LongPairedFile_FormsTheLongReadLibrary()
    {
        var shorts = Shorts();
        var viaFiles = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longInsertLength: 350, longInsertStdDev: 35, readFiles:
        [
            new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0),
            new VelvetReadFileDto(B(Fasta(LongReads().Take(2), "l")), "fasta", 5),
        ]);
        var viaParameters = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, extraReads: shorts.ToArray(),
            longPairs: [new ReadPairDto(LongReads()[0], LongReads()[1])], longInsertLength: 350, longInsertStdDev: 35);
        Assert.That(viaFiles.Contigs, Is.EqualTo(viaParameters.Contigs));
    }

    [Test]
    public void ReadFiles_Bzip2AutoFile_IsDecoded_AndTheForkFlushIsOptIn()
    {
        var shorts = Shorts();
        string plainLong = B(Fasta(LongReads(), "l"));
        var plain = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, runReport: true, readFiles:
            [new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0), new VelvetReadFileDto(plainLong, "auto", 4)]);
        var bzip2 = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, runReport: true, readFiles:
            [new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0), new VelvetReadFileDto(LongReadsBzip2, "auto", 4)]);
        Assert.That(bzip2.Contigs, Is.EqualTo(plain.Contigs));
        Assert.That(bzip2.Report!.ReadCount, Is.EqualTo(shorts.Count + 3));

        // 5 raw reads (under 4096 bytes of Sequences text) before a bzip2 file: the whole text is written twice by the packaged velveth (real: 5 / 40 / 100 / 560 raw reads, F1650)
        string fiveRaw = Convert.ToBase64String(Encoding.ASCII.GetBytes(string.Join('\n', shorts.Take(5)) + "\n"));
        var flushed = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, runReport: true, emulatePackagedBzip2ForkFlush: true, readFiles:
            [new VelvetReadFileDto(fiveRaw, "raw", 0), new VelvetReadFileDto(LongReadsBzip2, "auto", 4)]);
        var once = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, longMultCutoff: 1, runReport: true, readFiles:
            [new VelvetReadFileDto(fiveRaw, "raw", 0), new VelvetReadFileDto(LongReadsBzip2, "auto", 4)]);
        Assert.That(once.Report!.ReadCount, Is.EqualTo(5 + 3));
        Assert.That(flushed.Report!.ReadCount, Is.EqualTo(5 + 5 + 3));
    }

    [Test]
    public void ReadFiles_WholeReadSetCategories_RefuseConflictingParameters()
    {
        var files = new[] { new VelvetReadFileDto(B(Fasta(Shorts(), "s")), "fasta", 0), new VelvetReadFileDto(B(Fasta(LongReads(), "l")), "fasta", 4) };
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, longReads: LongReads(), readFiles: files), "longReads and a -long file");
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, kMax: 25, readFiles: files), "not with the multi-k driver");
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, readFiles: [new VelvetReadFileDto(B(Fasta(["ACGT"], "x")), "fasta", 8)]), "category 8");
    }
}
