// ASSEMBLY-DBG-001 (B10 R25b, F2360-F2364): velveth -create_binary (CnyUnifiedSeq and .names) and the reader velvetg uses, against the REAL velveth / velvetg 1.2.10
// (apt velvet 1.2.10+dfsg1-8). Oracle: tools/review/oracles/B10/velvet_binary_real_oracle.py; frozen corpus TestData/Assembly/velvet_binary_real_oracle.jsonl.gz (180 rows).

using System.Text;
using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetBinaryReal_R25b_Tests
{
    private static VelvetReadFormat Format(string f) => f switch
    {
        "fasta" or "fasta.gz" => VelvetReadFormat.Fasta,
        "fastq" or "fastq.gz" => VelvetReadFormat.Fastq,
        "raw" => VelvetReadFormat.Raw,
        "raw.gz" => VelvetReadFormat.RawGz,
        _ => VelvetReadFormat.Auto,
    };

    private static (VelvetBinarySequenceFiles Files, bool Bzip2, string TextFile) Write(JsonElement row)
    {
        bool bzip2 = false;
        var files = new List<VelvetReadFile>();
        foreach (var f in row.GetProperty("files").EnumerateArray())
        {
            bzip2 |= f.GetProperty("format").GetString() == "auto.bz2";
            files.Add(new VelvetReadFile(f.GetProperty("content").GetBytesFromBase64(), Format(f.GetProperty("format").GetString()!), f.GetProperty("category").GetInt32(),
                f.TryGetProperty("mate", out var mate) ? mate.GetBytesFromBase64() : null));
        }

        var reads = VelvetReadFiles.Read(files);
        bool strand = row.GetProperty("strand").GetBoolean(), paired = false;
        VelvetAlignmentReads? alignments = null;
        string kind = row.GetProperty("kind").GetString()!;
        if (kind != "files")
        {
            paired = row.GetProperty("paired").GetBoolean();
            var headers = reads.Names.ToList();
            alignments = kind == "bam"
                ? VelvetAlignmentReader.ReadBam(new MemoryStream(row.GetProperty("bam").GetBytesFromBase64()), headers, paired, strand)
                : VelvetAlignmentReader.ReadSam(row.GetProperty("sam").EnumerateArray().Select(l => l.GetString()!), headers, paired, strand);
        }

        return (VelvetBinarySequences.Write(reads, alignments, paired, strand, emulatePackagedBzip2ForkFlush: true), bzip2,
            VelvetReadFiles.Read(files, emulatePackagedBzip2ForkFlush: true).SequencesFileText());
    }

    [Test]
    public void Write_EqualsRealCnyUnifiedSeqAndNames_AndReadReturnsTheReadsOfTheTextFile()
    {
        var failures = new List<string>();
        var rows = OracleData.ReadRows("velvet_binary_real_oracle.jsonl");
        int compared = 0, readBack = 0;
        foreach (var row in rows)
        {
            if (row.GetProperty("exit_binary").GetInt32() != 0)
                continue;
            compared++;
            int id = row.GetProperty("case").GetInt32();
            try
            {
                var (files, bzip2, textFile) = Write(row);
                byte[] real = row.GetProperty("binary").GetBytesFromBase64();
                // header + store size: a file the fork flush touched can be longer on disk than its header says
                int size = 72 + (int)BitConverter.ToUInt64(real, 32);
                if (!real.AsSpan(0, size).SequenceEqual(files.Data))
                {
                    failures.Add($"row {id}: CnyUnifiedSeq differs ({size} / {files.Data.Length} bytes)");
                    continue;
                }

                if (row.GetProperty("names").GetString() != files.Names)
                {
                    failures.Add($"row {id}: names differ\n{row.GetProperty("names").GetString()}\nport:\n{files.Names}");
                    continue;
                }

                var back = VelvetBinarySequences.Read(real);
                if (bzip2 && row.GetProperty("kind").GetString() == "files" && textFile != row.GetProperty("sequences").GetString())
                {
                    failures.Add($"row {id}: the fork-flushed Sequences text differs");
                    continue;
                }

                if (bzip2)
                    continue;   // the text Sequences file of the packaged binary holds the fork-flushed reads twice (F1650); the binary file does not
                readBack++;
                var text = VelvetReadFiles.ReadSequencesFileText(row.GetProperty("sequences").GetString()!);
                if (!text.Sequences.Select(s => s.Replace('N', 'A')).SequenceEqual(back.Sequences) || !text.Categories.SequenceEqual(back.Categories)
                    || !text.Pairs.SequenceEqual(back.Pairs))
                    failures.Add($"row {id}: the reads read back differ");
                if (row.GetProperty("kind").GetString() != "files")
                {
                    // the packaged velveth keeps only the last M line of a read in the text file (F1251); the binary file keeps them all
                    var mLines = row.GetProperty("sequences").GetString()!.Split('\n').Where(l => l.StartsWith('M')).ToList();
                    var mapped = back.Mappings.Where(m => m.Count > 0).Select(m => $"M\t{m[^1].ReferenceId}\t{m[^1].Position}").ToList();
                    if (!mLines.SequenceEqual(mapped))
                        failures.Add($"row {id}: reference mappings differ");
                }
            }
            catch (Exception ex)
            {
                failures.Add($"row {id}: {ex}");
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(180));
            Assert.That(compared, Is.EqualTo(177));
            Assert.That(readBack, Is.GreaterThanOrEqualTo(100));
            Assert.That(failures, Is.Empty, $"{failures.Count} rows differ:\n" + string.Join("\n\n", failures.Take(4)));
        });
    }

    [Test]
    public void RealVelvetg_GivesTheSameAssemblyFromBinaryAndTextReads_ExceptWhenTheTextFileIsForkFlushed()
    {
        // recorded from the real programs: the port therefore assembles the reads of VelvetBinarySequences.Read with the pipeline verified for the text file
        var unexpected = OracleData.ReadRows("velvet_binary_real_oracle.jsonl")
            .Where(r => r.TryGetProperty("velvetg", out var g) && g.TryGetProperty("contigs.fa", out var c) && !c.GetBoolean()
                && r.GetProperty("files").EnumerateArray().All(f => f.GetProperty("format").GetString() != "auto.bz2"))
            .Select(r => r.GetProperty("case").GetInt32()).ToList();

        Assert.That(unexpected, Is.Empty);
    }

    [Test]
    public void Read_RefusesForeignUnfinishedAndDamagedFiles()
    {
        var files = VelvetBinarySequences.Write(VelvetReadFiles.Read(new[] { new VelvetReadFile(Encoding.ASCII.GetBytes(">r\nACGTACGTAC\n")) }));
        byte[] unfinished = (byte[])files.Data.Clone(), badBits = (byte[])files.Data.Clone();
        unfinished[64] = 0;
        badBits[^1] |= 0x40;

        Assert.Multiple(() =>
        {
            Assert.That(VelvetBinarySequences.Read(files.Data).Sequences, Is.EqualTo(new[] { "ACGTACGTAC" }));
            Assert.That(files.Names, Is.EqualTo(">r\t1\t0\n"));
            Assert.That(() => VelvetBinarySequences.Read(new byte[80]), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => VelvetBinarySequences.Read(unfinished), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => VelvetBinarySequences.Read(badBits), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => VelvetBinarySequences.Read(files.Data[..^1]), NUnit.Framework.Throws.TypeOf<FormatException>());
        });
    }
}
