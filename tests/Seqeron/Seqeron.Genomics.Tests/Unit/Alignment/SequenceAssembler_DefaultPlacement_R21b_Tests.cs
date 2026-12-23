// ASSEMBLY-COVER-001 / ASSEMBLY-SCAFFOLD-001 R21b (F1520-F1529) — the Bowtie 2 heuristic search is the default read placement.
// Source: bowtie2 2.5.2 (apt) run by tools/review/oracles/B10/bowtie2_default_flip_oracle.py (FASTA reads, `-p 1 --reorder`);
//         the exhaustive pigeonhole-window model is the explicit ReadPlacementOptions.Exhaustive / ExhaustiveLocal.
// Corpus: TestData/Assembly/bowtie2_default_flip_coverage_real_oracle.jsonl.gz (40 cases, 698 reads, real depth of the primary alignments).

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DefaultPlacement_R21b_Tests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void CalculateCoverage_DefaultPlacement_EqualsRealBowtie2Depth_On40Cases()
    {
        int cases = 0, reads = 0, aligned = 0, exhaustiveOnly = 0;
        foreach (var row in OracleData.ReadRows("bowtie2_default_flip_coverage_real_oracle.jsonl"))
        {
            string reference = row.GetProperty("ref").GetString()!;
            var rs = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var expected = row.GetProperty("depth").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            int[] depth = CalculateCoverage(reference, rs, 1);
            Assert.That(depth, Is.EqualTo(expected), $"case {cases}: the default placement is the real bowtie2 depth");
            Assert.That(CalculateCoverage(reference, rs, 1, true, placement: ReadPlacementOptions.EndToEnd), Is.EqualTo(expected), $"case {cases}");
            cases++;
            reads += rs.Count;
            aligned += row.GetProperty("aligned").GetInt32();
            // the exhaustive model aligns reads the binary leaves unaligned (F864): its depth is never lower
            int[] exhaustive = CalculateCoverage(reference, rs, 1, true, placement: ReadPlacementOptions.Exhaustive);
            if (exhaustive.Sum() > expected.Sum()) exhaustiveOnly++;
        }

        Assert.That((cases, reads, aligned), Is.EqualTo((40, 698, 519)));
        Assert.That(exhaustiveOnly, Is.GreaterThanOrEqualTo(10), "the explicit exhaustive model differs from the real tool on these cases (F864)");
    }

    [Test]
    public void DefaultOptions_EqualExplicitHeuristic_AndDifferFromExhaustive_ForAReadRealBowtie2LeavesUnaligned()
    {
        var rng = new Random(864);
        string reference = Rand(rng, 600);
        // 31-base read with a one-base deletion in the middle: no 22-base seed fits either half, so bowtie2 finds no seed hit and reports it unaligned
        // (real bowtie2 2.5.2: flag 4); the exhaustive model aligns it gapped (F864).
        string read = reference[100..115] + reference[116..132];
        var def = AlignRead(reference, read, ReadPlacementOptions.EndToEnd);
        var heuristic = AlignRead(reference, read, ReadPlacementOptions.EndToEnd with { Heuristic = new Bowtie2SearchOptions() });
        var exhaustive = AlignRead(reference, read, ReadPlacementOptions.Exhaustive);
        Assert.That(def, Is.EqualTo(heuristic));
        Assert.That(def, Is.Null, "bowtie2 2.5.2 leaves this read unaligned");
        Assert.That(exhaustive, Is.Not.Null);
        Assert.That(exhaustive!.Value.Cigar, Does.Contain("D"));

        // a 90-base read with the same deletion is aligned gapped by the heuristic (seeds of 22 fit each half): default == explicit heuristic
        string longRead = reference[100..145] + reference[146..191];
        var gapped = AlignRead(reference, longRead, ReadPlacementOptions.EndToEnd);
        Assert.That(gapped, Is.Not.Null);
        Assert.That(gapped!.Value.Cigar, Does.Contain("D"));
        Assert.That(gapped, Is.EqualTo(AlignRead(reference, longRead, ReadPlacementOptions.EndToEnd with { Heuristic = new Bowtie2SearchOptions() })));
    }

    [Test]
    public void LocalDefault_IsTheHeuristic_AndExhaustiveLocalIsExplicit()
    {
        var rng = new Random(865);
        string reference = Rand(rng, 500);
        string read = Rand(rng, 12) + reference[200..260]; // soft-clipped prefix
        var def = AlignRead(reference, read, ReadPlacementOptions.Local);
        Assert.That(def, Is.EqualTo(AlignRead(reference, read, ReadPlacementOptions.Local with { Heuristic = new Bowtie2SearchOptions() })));
        Assert.That(def, Is.Not.Null);
        Assert.That(def!.Value.Cigar, Does.StartWith("12S").Or.Contain("S"));
        var exhaustive = AlignRead(reference, read, ReadPlacementOptions.ExhaustiveLocal);
        Assert.That(exhaustive, Is.Not.Null);
        Assert.That(exhaustive!.Value.Score, Is.EqualTo(def.Value.Score));
    }

    [Test]
    public void ExhaustiveSearch_RejectsExplicitHeuristicParameters_AndUngappedStaysUnaffected()
    {
        var both = ReadPlacementOptions.EndToEnd with { ExhaustiveSearch = true, Heuristic = new Bowtie2SearchOptions() };
        Assert.Throws<ArgumentException>(() => AlignRead("ACGTACGTACGTACGTACGT", "ACGTACGTACGT", both));
        // Ungapped / Bowtie1Exact / Exhaustive are exhaustive by construction and have no -k/-a or pair model
        Assert.Throws<ArgumentException>(() => AlignReadMulti("ACGTACGTACGTACGTACGT", "ACGTACGTACGT", ReadPlacementOptions.Bowtie1Exact));
        Assert.Throws<ArgumentException>(() => AlignReadPair("ACGTACGTACGTACGTACGT", "ACGTACGT", "ACGTACGT", ReadPlacementOptions.Exhaustive));
        Assert.That(ReadPlacementOptions.Bowtie1Exact.ExhaustiveSearch, Is.True);
        Assert.That(ReadPlacementOptions.Exhaustive.ExhaustiveSearch, Is.True);
        Assert.That(ReadPlacementOptions.ExhaustiveLocal.Mode, Is.EqualTo(PlacementMode.Local));
        Assert.That(ReadPlacementOptions.EndToEnd.ExhaustiveSearch, Is.False);
        Assert.That(ReadPlacementOptions.Local.ExhaustiveSearch, Is.False);
    }

    [Test]
    public void PlaceReadPairs_Default_IsTheHeuristic_AndMatchesTheExplicitHeuristic()
    {
        var rng = new Random(21);
        string a = Rand(rng, 400), b = Rand(rng, 400);
        var pairs = new List<(string, string)>();
        for (int i = 0; i < 20; i++)
        {
            string left = a.Substring(10 + i * 10, 50);
            string right = new(b.Substring(60 + i * 5, 50).Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            pairs.Add((left, right));
        }

        var def = PlaceReadPairs([a, b], pairs);
        var explicitHeuristic = PlaceReadPairs([a, b], pairs, ReadPlacementOptions.EndToEnd with { Heuristic = new Bowtie2SearchOptions() });
        Assert.That(def, Is.EqualTo(explicitHeuristic));
        Assert.That(def, Has.Count.EqualTo(20));
        Assert.That(PlaceReadPairs([a, b], pairs, ReadPlacementOptions.Exhaustive), Is.EqualTo(def), "unique reads: both models agree");
    }

    [Test]
    public void CallerVisibleChange_OnTheFrozenCorpora_IsMeasured()
    {
        // counts of the default flip on the existing corpora (recorded in B10 F1520: exhaustive model -> Bowtie 2 heuristic default)
        int casesDiffer = 0, readsExhaustiveOnly = 0, readsDefaultOnly = 0, readsBoth = 0, readsBothSameAlignment = 0, reads = 0;
        foreach (var row in OracleData.ReadRows("bowtie2_default_flip_coverage_real_oracle.jsonl"))
        {
            string reference = row.GetProperty("ref").GetString()!;
            var rs = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            if (!CalculateCoverage(reference, rs, 1).SequenceEqual(CalculateCoverage(reference, rs, 1, true, placement: ReadPlacementOptions.Exhaustive))) casesDiffer++;
            foreach (string r in rs)
            {
                var d = AlignRead(reference, r, ReadPlacementOptions.EndToEnd);
                var e = AlignRead(reference, r, ReadPlacementOptions.Exhaustive);
                reads++;
                if (d is null && e is not null) readsExhaustiveOnly++;
                else if (d is not null && e is null) readsDefaultOnly++;
                else if (d is not null && e is not null)
                {
                    readsBoth++;
                    if (d.Value.Position == e.Value.Position && d.Value.Cigar == e.Value.Cigar && d.Value.Score == e.Value.Score && d.Value.Reverse == e.Value.Reverse) readsBothSameAlignment++;
                }
            }
        }

        int linkCasesDiffer = 0, linkCases = 0;
        foreach (var c in OracleData.ReadRows("readpairs_links_oracle.jsonl"))
        {
            var contigs = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var pairs = c.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
            double insert = c.GetProperty("insert").GetDouble(), sd = c.GetProperty("sd").GetDouble();
            var ori = Enum.Parse<LibraryOrientation>(c.GetProperty("ori").GetString()!);
            int k = c.GetProperty("k").GetInt32(), z = c.GetProperty("z").GetInt32();
            double a = c.GetProperty("a").GetDouble();
            bool uniq = c.GetProperty("unique").GetBoolean();
            var d = BuildScaffoldLinksFromPairs(contigs, pairs, insert, sd, k, a, ori, z, placement: ReadPlacementOptions.EndToEnd, uniqueOnly: uniq).Select(l => (l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight)).ToList();
            var e = BuildScaffoldLinksFromPairs(contigs, pairs, insert, sd, k, a, ori, z, placement: ReadPlacementOptions.Exhaustive, uniqueOnly: uniq).Select(l => (l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight)).ToList();
            linkCases++;
            if (!d.SequenceEqual(e)) linkCasesDiffer++;
        }

        TestContext.Out.WriteLine($"MEASURE coverage: cases differ {casesDiffer}/40; reads {reads}: exhaustive-only {readsExhaustiveOnly}, default-only {readsDefaultOnly}, both {readsBoth} (same alignment {readsBothSameAlignment}); links: {linkCasesDiffer}/{linkCases} cases differ");
        // frozen corpora, deterministic: the heuristic never places a read the exhaustive model rejects, and where both place one the alignment is the same
        Assert.Multiple(() =>
        {
            Assert.That((casesDiffer, reads), Is.EqualTo((34, 698)));
            Assert.That((readsExhaustiveOnly, readsDefaultOnly), Is.EqualTo((78, 0)));
            Assert.That((readsBoth, readsBothSameAlignment), Is.EqualTo((519, 519)));
            Assert.That((linkCasesDiffer, linkCases), Is.EqualTo((15, 34)));
        });
    }

    [Test]
    public void CalculateCoverage_Default_ScalesToA300KbReference_With3000Reads()
    {
        var rng = new Random(2121);
        string reference = Rand(rng, 300_000);
        var reads = Enumerable.Range(0, 3000).Select(_ =>
        {
            int st = rng.Next(0, reference.Length - 100);
            var c = reference.Substring(st, 100).ToCharArray();
            for (int m = rng.Next(0, 4); m > 0; m--) { int p = rng.Next(100); c[p] = c[p] == 'A' ? 'C' : 'A'; }
            return new string(c);
        }).ToList();
        var sw = System.Diagnostics.Stopwatch.StartNew();
        int[] depth = CalculateCoverage(reference, reads, 1);
        long defaultMs = sw.ElapsedMilliseconds;
        TestContext.Out.WriteLine($"MEASURE 300 kb / 3000 reads x 100: default {defaultMs} ms; depth sum {depth.Sum()}");
        Assert.That(depth.Sum(), Is.GreaterThan(290_000), "reads with at most 3 mismatches are aligned by the heuristic");
        Assert.That(defaultMs, Is.LessThan(120_000), "the exhaustive model needs ~0.3 s per read at 100 kb (56 s for 200 reads, R21b measurement); the heuristic ~1 ms");
    }
}
