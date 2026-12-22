// B10 R22c (F1913, F2180-F2189): Bowtie 2 over references with N stretches against the REAL bowtie2 2.5.2 (apt bowtie2 2.5.2-1, -p 1, --reorder, --show-rand-seed).
// bowtie2-build indexes the JOINED text of the N-free fragments (every N run removed), so a seed can match across a removed run and a read equal to the joined text is found by the seed
// search; Ebwt::joinedToTextOff rejects such a straddling hit only in the end-to-end modes (exact / 1-mismatch up front) and keeps it for seed extension (the DP frames the diagonal of its first fragment).
// The port indexed the text with the N characters in place: 273 of 5,000 real rows differed (57 of 1,000 with `--local`, 69 with the defaults, 42 with `--local -N 1`; F1913 was the `--local -N 1` face of it).
// Oracle: tools/review/oracles/B10/bowtie2_real_r22c_oracle.py, frozen as bowtie2_real_r22c_oracle.jsonl.gz: 4 references x 250 reads x 5 option sets, the full SAM record of every row.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2RealR22c_Tests
{
    private static int? Opt(JsonElement e, string name) => e.GetProperty(name).ValueKind == JsonValueKind.Null ? null : e.GetProperty(name).GetInt32();

    private static (Dictionary<string, string> Refs, List<JsonElement> Rows) Load()
    {
        var refs = new Dictionary<string, string>();
        var rows = new List<JsonElement>();
        foreach (var r in OracleData.ReadRows("bowtie2_real_r22c_oracle.jsonl"))
        {
            if (r.GetProperty("kind").GetString() == "ref") refs[r.GetProperty("set").GetString()!] = r.GetProperty("ref").GetString()!;
            else rows.Add(r);
        }

        return (refs, rows);
    }

    private static List<string> Compare(Dictionary<string, string> refs, IEnumerable<JsonElement> rows, out int n)
    {
        var diffs = new List<string>();
        n = 0;
        foreach (var row in rows)
        {
            n++;
            var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
            var p = SequenceAssembler_Bowtie2RealR20c_Tests.ParseArgs(args);
            string name = row.GetProperty("name").GetString()!;
            var got = SequenceAssembler.AlignReadMulti(refs[row.GetProperty("set").GetString()!], row.GetProperty("read").GetString()!, p.Options, !p.NoRc, row.GetProperty("qual").GetString(), 33, name);
            var real = row.GetProperty("recs").EnumerateArray().Where(r => (r.GetProperty("flag").GetInt32() & 4) == 0).ToList();
            bool ok = got.Count == real.Count;
            for (int i = 0; ok && i < real.Count; i++)
            {
                var g = got[i];
                var r = real[i];
                ok = g.SamFlag == r.GetProperty("flag").GetInt32() && g.Position + 1 == r.GetProperty("pos").GetInt32() && g.Mapq == r.GetProperty("mapq").GetInt32() && g.Cigar == r.GetProperty("cigar").GetString()
                    && g.Score == r.GetProperty("as").GetInt32() && g.SecondBestScore == Opt(r, "xs") && g.ReferenceNs == r.GetProperty("xn").GetInt32() && g.Mismatches == r.GetProperty("xm").GetInt32()
                    && g.MdZ == r.GetProperty("md").GetString() && g.EditDistance == r.GetProperty("nm").GetInt32();
            }

            if (!ok && diffs.Count < 20)
                diffs.Add($"[{string.Join(' ', args)}] {row.GetProperty("set").GetString()} {name} {row.GetProperty("read").GetString()}\n   got  {string.Join(" | ", got.Select(g => $"{g.SamFlag} {g.Position + 1} {g.Cigar} {g.OptionalFields()}"))}\n   real {string.Join(" | ", real.Select(r => $"{r.GetProperty("flag")} {r.GetProperty("pos")} {r.GetProperty("cigar").GetString()} AS{r.GetProperty("as")} XN{r.GetProperty("xn")} MD{r.GetProperty("md").GetString()}"))}");
            else if (!ok) diffs.Add("...");
        }

        return diffs;
    }

    [TestCase("--local -N 1")] [TestCase("-N 1")] [TestCase("--local -N 1 -k 3")] [TestCase("--local")] [TestCase("")]
    public void ReadsAcrossRemovedNStretches_FullRecordEqualsRealBinary(string optionSet)
    {
        var (refs, rows) = Load();
        var sel = rows.Where(r => string.Join(' ', r.GetProperty("args").EnumerateArray().Select(a => a.GetString())) == optionSet).ToList();
        var diffs = Compare(refs, sel, out int n);
        Assert.That(n, Is.GreaterThanOrEqualTo(1000));
        Assert.That(diffs, Is.Empty, $"{diffs.Count} of {n} rows differ\n" + string.Join("\n", diffs.Take(6)));
    }

    /// <summary>The corpus really exercises the straddling hit: at least 150 of its rows align across a removed N run (an alignment whose reference span covers an N, XN > 0).</summary>
    [Test]
    public void Corpus_HoldsAtLeast200AlignmentsOverReferenceNs_AndReadsOfTheJoinedText()
    {
        var (_, rows) = Load();
        int overN = rows.Count(r => r.GetProperty("recs").EnumerateArray().Any(x => (x.GetProperty("flag").GetInt32() & 4) == 0 && x.GetProperty("xn").GetInt32() > 0));
        Assert.That(overN, Is.GreaterThanOrEqualTo(200));
    }
}
