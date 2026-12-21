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

    /// <summary>R20d F1990: a -reference file behind a read stops velveth: the reads behind it are threaded (the long read still lies on a node), the graph is the one of the reads before it.</summary>
    [Test]
    public void ReadFiles_LateReference_StopsTheHashing_ButTheReadsBehindItAreThreaded()
    {
        var shorts = Shorts();
        var plain = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, runReport: true, exportFiles: true, readFiles: [new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0)]);
        var late = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, runReport: true, exportFiles: true, readFiles:
        [
            new VelvetReadFileDto(B(Fasta(shorts, "s")), "fasta", 0),
            new VelvetReadFileDto(B(Fasta([Genome[..400]], "ref")), "fasta", 6),
            new VelvetReadFileDto(B(Fasta([LongReads()[0]], "l")), "fasta", 4),
        ]);
        static int LongNb(string stats) => stats.Split('\n').Skip(1).Where(l => l.Length > 0).Sum(l => int.Parse(l.Split('\t')[9]));
        Assert.Multiple(() =>
        {
            Assert.That(late.Contigs, Is.EqualTo(plain.Contigs), "the long read behind the late reference adds no k-mer");
            Assert.That(late.Report!.ReadCount, Is.EqualTo(shorts.Count + 2));
            Assert.That(LongNb(plain.Report!.StatsText!), Is.EqualTo(0));
            Assert.That(LongNb(late.Report!.StatsText!), Is.GreaterThanOrEqualTo(1), "the long read is threaded");
        });
    }

    /// <summary>R20d F1993: a -short2 file (category 2) is library 2 without pairs: its reads count in short2_nb of stats.txt.</summary>
    [Test]
    public void ReadFiles_Short2File_BelongsToLibrary2()
    {
        var shorts = Shorts();
        var first = shorts.Take(40).ToList();
        var second = shorts.Skip(40).Take(40).ToList();
        var r = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, cleanGraph: true, runReport: true, exportFiles: true, readFiles:
            [new VelvetReadFileDto(B(Fasta(first, "s")), "fasta", 0), new VelvetReadFileDto(B(Fasta(second, "t")), "fasta", 2)]);
        static int Column(string stats, int c) => stats.Split('\n').Skip(1).Where(l => l.Length > 0).Sum(l => (int)double.Parse(l.Split('\t')[c], System.Globalization.CultureInfo.InvariantCulture));
        Assert.That(Column(r.Report!.StatsText!, 11), Is.GreaterThan(0), "short2_nb");
        Assert.That(Column(r.Report!.StatsText!, 10), Is.GreaterThan(0), "short1_nb");
    }
}
