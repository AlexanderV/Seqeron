using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R16-WP15 (F1480-F1484): the read-file parser, the Sequences file round trip, the fixed-buffer emulation and the glibc merge sort keep their invariants on random input.</summary>
[TestFixture]
public class AssemblyVelvetLeftoversWp15FuzzTests
{
    private static string RandomSeq(Random rng, int length, string alphabet) => new(Enumerable.Range(0, length).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static byte[] RandomFasta(Random rng, int n, bool noisy)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < n; i++)
        {
            int len = noisy ? new[] { 0, 1, 59, 60, 61, 120, 150 }[rng.Next(7)] : rng.Next(25, 90);
            string body = RandomSeq(rng, len, noisy ? "ACGTacgtNnRY-*." : "ACGT");
            int wrap = rng.Next(3) == 0 ? 0 : rng.Next(10, 70);
            sb.Append('>').Append('r').Append(i).Append(rng.Next(3) == 0 ? " comment" : "").Append(rng.Next(4) == 0 ? "\r\n" : "\n");
            if (wrap == 0 || body.Length == 0)
                sb.Append(body).Append('\n');
            else
                for (int j = 0; j < body.Length; j += wrap)
                    sb.Append(body, j, Math.Min(wrap, body.Length - j)).Append('\n');
        }

        return Encoding.ASCII.GetBytes(sb.ToString());
    }

    private static byte[] Gzip(byte[] data)
    {
        using var ms = new MemoryStream();
        using (var gz = new GZipStream(ms, CompressionLevel.SmallestSize, leaveOpen: true))
            gz.Write(data);
        return ms.ToArray();
    }

    [Test]
    public void ReadFiles_RandomFasta_PlainAndGzipAndAuto_AgreeAndRoundTrip()
    {
        for (int seed = 0; seed < 60; seed++)
        {
            var rng = new Random(seed);
            byte[] fasta = RandomFasta(rng, rng.Next(1, 12), seed % 2 == 1);
            int category = rng.Next(2);
            var plain = VelvetReadFiles.Read([new VelvetReadFile(fasta, VelvetReadFormat.Fasta, category)]);
            var gz = VelvetReadFiles.Read([new VelvetReadFile(Gzip(fasta), VelvetReadFormat.Fasta, category)]);
            var auto = VelvetReadFiles.Read([new VelvetReadFile(Gzip(fasta), VelvetReadFormat.Auto, category)]);
            Assert.That(gz.Sequences, Is.EqualTo(plain.Sequences));
            Assert.That(auto.Sequences, Is.EqualTo(plain.Sequences));
            Assert.That(plain.Sequences.All(s => s.All(c => c is 'A' or 'C' or 'G' or 'T' or 'N')), Is.True);
            Assert.That(plain.Names, Has.Count.EqualTo(plain.Sequences.Count));
            string text = plain.SequencesFileText();
            var (sequences, categories, pairs) = VelvetReadFiles.ReadSequencesFileText(text);
            Assert.That(sequences, Is.EqualTo(plain.Sequences));
            Assert.That(categories, Is.EqualTo(plain.Categories));
            Assert.That(pairs, Is.EqualTo(plain.Pairs));
            foreach (var (a, b) in plain.Pairs)
                Assert.That(b, Is.EqualTo(a + 1));
            if (category == 0)
                Assert.That(plain.Pairs, Is.Empty);
        }
    }

    [Test]
    public void ReadFiles_RandomFastq_MatchesTheFastaOfTheSameReads()
    {
        for (int seed = 0; seed < 40; seed++)
        {
            var rng = new Random(seed);
            int n = rng.Next(1, 10);
            var reads = Enumerable.Range(0, n).Select(_ => RandomSeq(rng, rng.Next(20, 80), "ACGT")).ToList();
            string fastq = string.Concat(reads.Select((s, i) => $"@r{i} x\n{s}\n+\n{new string('I', s.Length)}\n"));
            string fasta = string.Concat(reads.Select((s, i) => $">r{i} x\n{s}\n"));
            var q = VelvetReadFiles.Read([new VelvetReadFile(Encoding.ASCII.GetBytes(fastq), VelvetReadFormat.Fastq)]);
            var a = VelvetReadFiles.Read([new VelvetReadFile(Encoding.ASCII.GetBytes(fasta), VelvetReadFormat.Fasta)]);
            Assert.That(q.Sequences, Is.EqualTo(a.Sequences));
            Assert.That(q.Names, Is.EqualTo(a.Names));
        }
    }

    [Test]
    public void FixedBufferEmulation_RandomSam_ThrowsExactlyWhenALineIsTooLong()
    {
        for (int seed = 0; seed < 40; seed++)
        {
            var rng = new Random(seed);
            string genome = RandomSeq(rng, 6000, "ACGT");
            var lines = new List<string>();
            bool anyLong = false;
            for (int i = 0; i < rng.Next(2, 8); i++)
            {
                int len = seed % 3 == 0 && i == 1 ? rng.Next(2400, 2700) : rng.Next(30, 120);
                string seq = genome.Substring(rng.Next(0, 3000), len);
                string line = $"q{i}\t0\tchr1\t{rng.Next(1, 3000)}\t60\t{len}M\t*\t0\t0\t{seq}\t{new string('I', len)}";
                anyLong |= line.Length >= 4999;
                lines.Add(line);
            }

            if (anyLong)
                Assert.Throws<InvalidOperationException>(() => VelvetAlignmentReader.ReadSam(lines, ["chr1"], emulatePackagedFixedBuffers: true));
            else
                Assert.That(VelvetAlignmentReader.ReadSam(lines, ["chr1"], emulatePackagedFixedBuffers: true).Sequences, Has.Count.EqualTo(lines.Count));
            Assert.That(VelvetAlignmentReader.ReadSam(lines, ["chr1"]).Sequences, Has.Count.EqualTo(lines.Count), "no limit by default");
        }
    }

    [Test]
    public void GlibcMergeSort_RandomInput_IsAPermutation_StableForConsistentComparators_AndDeterministic()
    {
        for (int seed = 0; seed < 100; seed++)
        {
            var rng = new Random(seed);
            int n = rng.Next(0, 120);
            var items = Enumerable.Range(0, n).Select(i => (Key: rng.Next(0, 10), Index: i)).ToArray();
            var sorted = items.ToArray();
            GlibcMergeSort.Sort(sorted, (a, b) => a.Key.CompareTo(b.Key));
            Assert.That(sorted.OrderBy(x => x.Index), Is.EqualTo(items.OrderBy(x => x.Index)), "permutation");
            Assert.That(sorted, Is.EqualTo(items.OrderBy(x => x.Key).ToArray()), "stable on a consistent comparator");
            // an inconsistent comparator (never "less" for a mismatch): still a permutation, and the same twice
            var odd = items.ToArray();
            var again = items.ToArray();
            GlibcMergeSort.Sort(odd, (a, b) => a.Key % 2 != b.Key % 2 ? (a.Key % 2 > b.Key % 2 ? 1 : 0) : a.Key.CompareTo(b.Key));
            GlibcMergeSort.Sort(again, (a, b) => a.Key % 2 != b.Key % 2 ? (a.Key % 2 > b.Key % 2 ? 1 : 0) : a.Key.CompareTo(b.Key));
            Assert.That(odd.OrderBy(x => x.Index), Is.EqualTo(items.OrderBy(x => x.Index)));
            Assert.That(again, Is.EqualTo(odd));
        }
    }
}
