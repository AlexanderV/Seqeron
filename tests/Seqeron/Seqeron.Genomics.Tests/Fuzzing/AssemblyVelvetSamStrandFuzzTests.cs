namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R15b (F1250-F1252): the SAM / BAM reader, the strand-specific hashing and the velvetg file texts never throw on valid random input, are deterministic and keep their invariants.</summary>
[TestFixture]
public class AssemblyVelvetSamStrandFuzzTests
{
    private static string Genome(Random rng, int length) => new(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static List<string> RandomSam(Random rng, string genome, bool paired)
    {
        var lines = new List<string> { "@HD\tVN:1.6", $"@SQ\tSN:chr1\tLN:{genome.Length}" };
        int count = rng.Next(5, 60);
        for (int i = 0; i < count; i++)
        {
            int len = rng.Next(20, 41), pos = rng.Next(0, genome.Length - len);
            string seq = genome.Substring(pos, len);
            if (rng.Next(6) == 0)
                seq = seq.ToLowerInvariant();
            if (rng.Next(8) == 0)
                seq = seq[..5] + "N" + seq[6..];
            string cigar = rng.Next(4) switch { 0 => $"{len}M", 1 => $"3S{len - 3}M", 2 => $"10M2D{len - 10}M", _ => $"10M1I{len - 11}M" };
            int flag = (rng.Next(2) == 0 ? 0 : 16) | (paired ? (rng.Next(2) == 0 ? 0x41 : 0x81) : 0) | (rng.Next(15) == 0 ? 4 : 0);
            string name = paired && rng.Next(3) != 0 ? $"p{i / 2}" : $"q{i}";
            lines.Add($"{name}\t{flag}\tchr1\t{pos + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{new string('I', len)}");
        }

        return lines;
    }

    [Test]
    public void Reader_RandomSam_IsDeterministic_AndConsistent()
    {
        for (int seed = 0; seed < 40; seed++)
        {
            var rng = new Random(seed);
            string genome = Genome(rng, 400);
            bool paired = seed % 2 == 0;
            var lines = RandomSam(rng, genome, paired);
            var a = VelvetAlignmentReader.ReadSam(lines, ["chr1"], paired);
            var b = VelvetAlignmentReader.ReadSam(lines, ["chr1"], paired);
            Assert.That(b.Sequences, Is.EqualTo(a.Sequences));
            Assert.That(b.Mappings.Select(m => m.ToList()), Is.EqualTo(a.Mappings.Select(m => m.ToList())));
            Assert.That(a.Names, Has.Count.EqualTo(a.Sequences.Count));
            Assert.That(a.Categories, Has.Count.EqualTo(a.Sequences.Count));
            Assert.That(a.Sequences.All(s => s.All(c => c is 'A' or 'C' or 'G' or 'T' or 'N')), Is.True);
            Assert.That(a.Sequences.Count, Is.LessThanOrEqualTo(a.RecordCount));
            foreach (var (first, second) in a.Pairs)
            {
                Assert.That(second, Is.EqualTo(first + 1));
                Assert.That(a.Categories[first] % 2, Is.EqualTo(1));
            }

            if (!paired)
                Assert.That(a.Pairs, Is.Empty);
            var last = VelvetAlignmentReader.ReadSam(lines, ["chr1"], paired, emulatePackagedMappingOverlap: true);
            Assert.That(last.Mappings.All(m => m.Count <= 1), Is.True);
            for (int i = 0; i < a.Mappings.Count; i++)
                if (a.Mappings[i].Count > 0)
                    Assert.That(last.Mappings[i].Single(), Is.EqualTo(a.Mappings[i][^1]));
        }
    }

    [Test]
    public void StrandSpecific_RandomPairs_NeverThrows_AndIsDeterministic()
    {
        for (int seed = 0; seed < 12; seed++)
        {
            var rng = new Random(seed);
            string genome = Genome(rng, 300);
            var reads = new List<string>();
            for (int p = 0; p + 120 <= genome.Length; p += 7)
            {
                reads.Add(genome.Substring(p, 35));
                reads.Add(genome.Substring(p + 85, 35));
            }

            var libs = new[] { new PebbleLibrary(Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), 120, 12) };
            var a = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 15, null, cleanGraph: true, strandSpecific: true);
            var b = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 15, null, cleanGraph: true, strandSpecific: true);
            Assert.That(b, Is.EqualTo(a));
            Assert.That(a.All(c => c.All(x => x is 'A' or 'C' or 'G' or 'T' or 'N')), Is.True);
        }
    }

    [Test]
    public void FileTexts_RandomReads_AreWellFormed_AndDoNotChangeTheContigs()
    {
        for (int seed = 0; seed < 10; seed++)
        {
            var rng = new Random(100 + seed);
            string genome = Genome(rng, 300);
            var reads = Enumerable.Range(0, 70).Select(i => genome.Substring(rng.Next(0, 260), 40)).ToList();
            var report = new VelvetRunReport { ExportFiles = true };
            var withFiles = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, null, cleanGraph: true, report: report);
            var without = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, null, cleanGraph: true);
            Assert.That(withFiles, Is.EqualTo(without));
            var stats = report.StatsText!.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            Assert.That(stats[0], Does.StartWith("ID\tlgth\tout\tin\tlong_cov"));
            Assert.That(stats.Skip(1).All(l => l.Split('\t').Length == 12), Is.True);
            var graph = report.LastGraphText!.Split('\n');
            Assert.That(graph[0].Split('\t'), Has.Length.EqualTo(4));
            Assert.That(report.Graph2Text, Is.Not.Null);
            Assert.That(report.AmosText, Does.Contain("{RED"));
        }
    }
}
