using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R16-WP10 (spades.py driver options): random reads of random lengths (junk, N, empty, short) with <c>-k auto</c>, the <c>--sc</c> / <c>--isolate</c> modes,
/// <c>--cov-cutoff</c> and <c>--disable-rr</c> never throw except the documented argument errors; the auto k list is the driver rule; results are ACGT-only, canonical, sorted and deterministic;
/// <c>--isolate</c> equals <c>careful</c>; the disabled repeat resolution has no scaffolds and single-edge paths.
/// </summary>
[TestFixture]
public class AssemblySpadesDriverModesFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static List<string> Reads(Random rng, int rl, out string genome)
    {
        genome = new(Enumerable.Range(0, rng.Next(150, 420)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + rl <= genome.Length; s += rng.Next(1, 5))
        {
            string read = genome.Substring(s, rl);
            if (rng.Next(12) == 0) read = read.Remove(rng.Next(read.Length), 1).Insert(rng.Next(read.Length), "ACGTN"[rng.Next(5)].ToString());
            reads.Add(rng.Next(2) == 0 ? read : Rc(read));
        }

        for (int i = rng.Next(0, 4); i > 0; i--) reads.Add(new string(Enumerable.Range(0, rng.Next(0, 70)).Select(_ => "ACGTN"[rng.Next(5)]).ToArray()));
        return reads;
    }

    private static void CheckContigs(IReadOnlyList<string> contigs)
    {
        foreach (string c in contigs)
        {
            Assert.That(c.All(ch => "ACGT".Contains(ch)), Is.True);
            Assert.That(string.CompareOrdinal(c, Rc(c)), Is.LessThanOrEqualTo(0), "canonical strand");
        }

        Assert.That(contigs.SequenceEqual(contigs.OrderBy(c => c, StringComparer.Ordinal)), Is.True, "sorted");
    }

    [Test]
    public void AutoK_And_Modes_RandomReads_HoldInvariants()
    {
        var rng = new Random(20261216);
        int assembled = 0, tooShort = 0;
        for (int it = 0; it < 90; it++)
        {
            int rl = rng.Next(0, 6) == 0 ? rng.Next(10, 24) : rng.Next(26, 60);
            var reads = Reads(rng, rl, out _);
            var mode = (SpadesAssemblyMode)rng.Next(0, 3);
            bool careful = mode != SpadesAssemblyMode.Isolate && rng.Next(3) == 0;
            SpadesCoverageCutoff? cutoff = rng.Next(4) switch { 0 => SpadesCoverageCutoff.Auto, 1 => SpadesCoverageCutoff.Of(rng.Next(1, 6)), 2 => SpadesCoverageCutoff.Off, _ => null };
            int estimated = SpadesEstimatedReadLength(reads);
            var auto = SpadesAutoKSizes(estimated, mode == SpadesAssemblyMode.SingleCell);
            Assert.That(auto.All(k => k < estimated && k % 2 == 1), Is.True);
            Assert.That(auto.SequenceEqual(auto.OrderBy(k => k)), Is.True);
            AssemblyResult result;
            double? bounds = null;
            var cut = cutoff?.ApplyTo(new SpadesSimplificationOptions()) ?? new SpadesSimplificationOptions();
            if (SpadesFuzzAbort.NoKmers(reads, auto, cut))
            {
                Assert.That(() => SequenceAssembler.AssembleDeBruijnSpades(reads, null, null, null, careful, 0, null, null, null, mode, cutoff),
                    NUnit.Framework.Throws.ArgumentException.With.Message.Contains("No kmers were extracted from reads"));
                continue;
            }

            if (SpadesFuzzAbort.Expected(reads, auto, null, null, cut, mode))
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, null, null, null, careful, 0, null, null, null, mode, cutoff));
                (bounds, cutoff) = (0.0, null);        // F3900: the other invariants with the coverage model replaced
            }

            try
            {
                result = SequenceAssembler.AssembleDeBruijnSpades(reads, null, bounds, bounds, careful, 0, null, null, null, mode, cutoff);
            }
            catch (ArgumentOutOfRangeException) when (auto.Count == 0)
            {
                tooShort++;
                continue;
            }
            catch (ArgumentException e) when (e.Message.Contains("No kmers were extracted") && SpadesFuzzAbort.NoReadKmerAtSomeK(reads, auto, cut))
            {
                continue;
            }

            assembled++;
            CheckContigs(result.Contigs);
            var again = SequenceAssembler.AssembleDeBruijnSpades(reads, null, bounds, bounds, careful, 0, null, null, null, mode, cutoff);
            Assert.That(again.Contigs.ToArray(), Is.EqualTo(result.Contigs.ToArray()), "deterministic");
            var explicitKs = SequenceAssembler.AssembleDeBruijnSpades(reads, auto, bounds, bounds, careful, 0, null, null, null, mode, cutoff);
            Assert.That(explicitKs.Contigs.ToArray(), Is.EqualTo(result.Contigs.ToArray()), "kSizes = null is the auto list");
            if (mode == SpadesAssemblyMode.Isolate)
            {
                var carefulRun = SequenceAssembler.AssembleDeBruijnSpades(reads, auto, bounds, bounds, true, 0, null, null, null, SpadesAssemblyMode.Default, cutoff);
                Assert.That(result.Contigs.ToArray(), Is.EqualTo(carefulRun.Contigs.ToArray()), "isolate_mode.info is careful_mode.info");
            }
        }

        Assert.That(assembled, Is.GreaterThanOrEqualTo(60));
        Assert.That(tooShort, Is.GreaterThanOrEqualTo(1), "reads of 21 bases or fewer have no k left");
    }

    [Test]
    public void DisableRepeatResolution_RandomPairedReads_HoldInvariants()
    {
        var rng = new Random(20261217);
        int checkedRows = 0;
        for (int it = 0; it < 30; it++)
        {
            int rl = rng.Next(36, 52);
            string genome = new(Enumerable.Range(0, rng.Next(300, 700)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int s = 0; s + 160 <= genome.Length; s += rng.Next(2, 6))
            {
                reads.Add(genome.Substring(s, rl));
                reads.Add(Rc(genome.Substring(s + 160 - rl, rl)));
            }

            var libs = new List<SpadesPairedLibrary> { new(160, 12) };
            var mode = (SpadesAssemblyMode)rng.Next(0, 3);
            var result = SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, libs, mode: mode, disableRepeatResolution: true);
            Assert.That(result.Scaffolds, Is.Empty);
            foreach (var path in result.Contigs)
            {
                Assert.That(path.Edges.Count, Is.EqualTo(1));
                Assert.That(path.Sequence.All(ch => "ACGT".Contains(ch)), Is.True);
            }

            var graph = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { 21 }, null, null, false, 0, null, libs[0], null, mode);
            Assert.That(result.Contigs.Select(c => string.CompareOrdinal(c.Sequence, Rc(c.Sequence)) <= 0 ? c.Sequence : Rc(c.Sequence)).OrderBy(c => c, StringComparer.Ordinal).ToArray(),
                Is.EqualTo(graph.Contigs.ToArray()), "the contigs are the simplified graph edges");
            checkedRows++;
        }

        Assert.That(checkedRows, Is.EqualTo(30));
    }

    [Test]
    public void SingleCellModeAcceptsMatePairLibraries_AndIsolateRejectsCarefulOnEveryEntry()
    {
        var reads = new List<string> { new string('A', 40), new string('C', 40), new string('G', 40), new string('T', 40) };
        var mp = new SpadesPairedLibrary(2000, 100, Type: SpadesLibraryType.HighQualityMatePairs);
        // R22b (F1843): --sc selects scaffolding_mode old, under which an hq-mate-pair library adds no extender (100 of 100 real rows equal); it used to be rejected
        Assert.DoesNotThrow(() => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(200, 10), mp }, mode: SpadesAssemblyMode.SingleCell));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { 21 }, null, null, true, 0, null, null, null, SpadesAssemblyMode.Isolate));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(200, 10) }, careful: true, mode: SpadesAssemblyMode.Isolate));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { 21 }, null, null, false, 0, null, null, null, (SpadesAssemblyMode)99));
    }
}
