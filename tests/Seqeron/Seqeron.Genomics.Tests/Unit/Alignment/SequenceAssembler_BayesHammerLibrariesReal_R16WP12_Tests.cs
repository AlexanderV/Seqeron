// ASSEMBLY-DBG-001 R16-WP12 (F1420-F1424): BayesHammer over SEVERAL libraries against the real spades.py 3.15.5 (hammer ON: no --only-assembler, --phred-offset 33, -t 1).
// hammer builds one k-mer index over the reads of every library. Oracle: tools/review/oracles/B10/spades_hammer_libs_real.py (spades_hammer_libs_real.jsonl): 2-3 libraries per row
// (paired-end --pe1/--pe2 and single-end -s) with substitutions, low-quality error positions and Q2 tails; frozen: the corrected reads of every library file (corrected/*.cor.fastq)
// and before_rr.fasta of the run with hammer and of the run with --only-assembler.

using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BayesHammerLibrariesReal_R16WP12_Tests
{
    private sealed record Row(int Id, int[] Ks, bool Differs, List<(string Kind, double Insert, double Sd, List<(string S, string Q)[]> Recs)> Libs,
        Dictionary<string, List<(string Name, string Seq)>> Corrected, string[] On, string[] Off);

    private static List<Row> Load()
    {
        var rows = new List<Row>();
        foreach (var r in OracleData.ReadRows("spades_hammer_libs_real.jsonl"))
        {
            var libs = r.GetProperty("libs").EnumerateArray().Select(l => (
                l.GetProperty("kind").GetString()!, l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(),
                l.GetProperty("recs").EnumerateArray().Select(rec => rec.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToArray()).ToList())).ToList();
            var cor = r.GetProperty("corrected").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList());
            rows.Add(new Row(r.GetProperty("id").GetInt32(), r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToArray(), r.GetProperty("differs").GetBoolean(), libs, cor,
                r.GetProperty("beforeRrOn").EnumerateArray().Select(x => x.GetString()!).ToArray(), r.GetProperty("beforeRrOff").EnumerateArray().Select(x => x.GetString()!).ToArray()));
        }

        return rows;
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
    private static string[] Canon(IEnumerable<string> c) => c.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(s => s, StringComparer.Ordinal).ToArray();

    private static BayesHammerLibrary ToLibrary((string Kind, double Insert, double Sd, List<(string S, string Q)[]> Recs) l)
        => l.Kind == "pe"
            ? new BayesHammerLibrary(l.Recs.Select(r => r[0].S).ToList(), l.Recs.Select(r => (string?)r[0].Q).ToList(), l.Recs.Select(r => r[1].S).ToList(), l.Recs.Select(r => (string?)r[1].Q).ToList())
            : new BayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, l.Recs.Select(r => r[0].S).ToList(), l.Recs.Select(r => (string?)r[0].Q).ToList());

    private static readonly BayesHammerOptions Hammer = new() { QualityOffset = 33 };

    /// <summary>The corrected reads of every library (pairs, unpaired mates, single reads) equal the real corrected FASTQ files.</summary>
    [Test]
    public void CorrectedReads_OfEveryLibrary_MatchRealHammer()
    {
        var bad = new List<string>();
        int rows = 0, readsChecked = 0, changed = 0, dropped = 0;
        foreach (var row in Load())
        {
            var result = CorrectReadsBayesHammerLibraries(row.Libs.Select(ToLibrary).ToList(), Hammer);
            Assert.That(result, Has.Count.EqualTo(row.Libs.Count));
            for (int li = 0; li < row.Libs.Count; li++)
            {
                var lib = row.Libs[li];
                var res = result[li];
                string tag = $"row {row.Id} lib {li}";
                if (lib.Kind == "pe")
                {
                    var left = row.Corrected.Single(kv => Regex.IsMatch(kv.Key, $@"^l{li}_1\.")).Value;
                    var right = row.Corrected.Single(kv => Regex.IsMatch(kv.Key, $@"^l{li}_2\.")).Value;
                    var unp = row.Corrected.Single(kv => Regex.IsMatch(kv.Key, $@"^l{li}__unpaired\.")).Value;
                    if (left.Count != res.LeftReads.Count) { bad.Add($"{tag}: pairs {res.LeftReads.Count} vs {left.Count}"); continue; }
                    for (int i = 0; i < left.Count; i++)
                    {
                        if (left[i].Seq != res.PaddedLeftReads[i] || right[i].Seq != res.PaddedRightReads[i]) bad.Add($"{tag} pair {i}");
                        if (left[i].Name != $"l{li}p{res.PairIndices[i]}/1") bad.Add($"{tag} pair {i}: index {res.PairIndices[i]} vs {left[i].Name}");
                    }

                    if (!unp.Select(x => x.Seq).OrderBy(x => x, StringComparer.Ordinal).SequenceEqual(res.PaddedSingleReads.OrderBy(x => x, StringComparer.Ordinal))) bad.Add($"{tag}: unpaired {res.SingleReads.Count} vs {unp.Count}");
                    readsChecked += 2 * lib.Recs.Count;
                    dropped += 2 * lib.Recs.Count - 2 * left.Count - unp.Count;
                }
                else
                {
                    var single = row.Corrected.Single(kv => Regex.IsMatch(kv.Key, $@"^l{li}_s\.")).Value;
                    if (!single.Select(x => x.Seq).SequenceEqual(res.PaddedSingleReads)) bad.Add($"{tag}: single {res.SingleReads.Count} vs {single.Count}");
                    readsChecked += lib.Recs.Count;
                    dropped += lib.Recs.Count - single.Count;
                }
            }

            changed += result.Sum(r => (int)r.Statistics.ChangedReads);
            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows} reads {readsChecked} dropped {dropped} changed (summed counters) {changed} mismatches {bad.Count}\n" + string.Join("\n", bad.Take(40)));
        Assert.That(rows, Is.GreaterThanOrEqualTo(40));
        Assert.That(bad, Is.Empty);
    }

    /// <summary>The corrected dataset of all libraries assembled by <see cref="AssembleDeBruijnSpadesCorrectedLibraries"/> gives the real before_rr.fasta of spades.py with hammer.</summary>
    [Test]
    public void HammerPipeline_OfSeveralLibraries_MatchesRealBeforeRr()
    {
        var bad = new List<string>();
        int rows = 0, differing = 0, offEqualsOn = 0;
        var options = new SpadesSimplificationOptions { CorrectMismatches = true };
        foreach (var row in Load())
        {
            var libs = row.Libs.Select(l => new SpadesHammerLibrary(ToLibrary(l), l.Kind == "pe" ? new SpadesPairedLibrary(l.Insert, l.Sd) : null)).ToList();
            var got = AssembleDeBruijnSpadesCorrectedLibraries(libs, row.Ks, Hammer, null, null, false, 0, options, disableRepeatResolution: true);
            if (!Canon(got.Contigs).SequenceEqual(Canon(row.On))) bad.Add($"row {row.Id}: hammer on, {got.Contigs.Count} contigs vs {row.On.Length}");
            if (row.Differs)
            {
                differing++;
                if (Canon(got.Contigs).SequenceEqual(Canon(row.Off))) offEqualsOn++;
            }

            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows} (hammer on/off differ in {differing}; C# hammer result equals the --only-assembler output in {offEqualsOn} of them) mismatches {bad.Count}\n" + string.Join("\n", bad.Take(40)));
        Assert.That(differing, Is.GreaterThanOrEqualTo(20));
        Assert.That(offEqualsOn, Is.EqualTo(0));
        Assert.That(bad, Is.Empty);
    }

    /// <summary>Without BayesHammer (<c>--only-assembler</c>) the same libraries give the real run without hammer; hammer on and off differ in the rows flagged.</summary>
    [Test]
    public void OnlyAssembler_OfSeveralLibraries_MatchesRealBeforeRrWithoutHammer()
    {
        var bad = new List<string>();
        var options = new SpadesSimplificationOptions { CorrectMismatches = true };
        foreach (var row in Load())
        {
            var reads = new List<string>();
            var paired = new List<SpadesPairedLibrary>();
            foreach (var l in row.Libs)
            {
                int start = reads.Count, n = l.Recs.Count;
                if (l.Kind == "pe")
                {
                    reads.AddRange(l.Recs.Select(r => r[0].S)); reads.AddRange(l.Recs.Select(r => r[1].S));
                    paired.Add(new SpadesPairedLibrary(l.Insert, l.Sd, Pairs: Enumerable.Range(0, n).Select(i => (start + i, start + n + i)).ToList()));
                }
                else reads.AddRange(l.Recs.Select(r => r[0].S));
            }

            var got = AssembleDeBruijnSpades(reads, row.Ks, null, null, false, 0, options, paired.Count > 0 ? paired[0] : null, paired.Count > 1 ? paired.Skip(1).ToList() : null, disableRepeatResolution: true);
            if (!Canon(got.Contigs).SequenceEqual(Canon(row.Off))) bad.Add($"row {row.Id}: {got.Contigs.Count} contigs vs {row.Off.Length}");
        }

        TestContext.Out.WriteLine($"mismatches {bad.Count}\n" + string.Join("\n", bad.Take(40)));
        Assert.That(bad, Is.Empty);
    }
}
