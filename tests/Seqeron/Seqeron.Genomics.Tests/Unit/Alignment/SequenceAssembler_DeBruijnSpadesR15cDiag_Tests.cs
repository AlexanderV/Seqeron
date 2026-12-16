using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR15cDiag_Tests
{
    private static string Canonical(string s) { string r = R11.Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }
    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    internal static List<SpadesPairedLibrary> Libs(JsonElement row)
    {
        var libs = new List<SpadesPairedLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            var idx = l.GetProperty("idx").EnumerateArray().Select(j => j.GetInt32()).ToList();
            var pairs = Enumerable.Range(idx[0], idx[1] - idx[0]).Select(j => (2 * j, 2 * j + 1)).ToList();
            var type = l.TryGetProperty("type", out var t) && t.GetString() == "hqmp" ? SpadesLibraryType.HighQualityMatePairs : SpadesLibraryType.PairedEnd;
            string o = l.GetProperty("orient").GetString()!;
            var orient = o switch { "rf" => SpadesLibraryOrientation.ReverseForward, "ff" => SpadesLibraryOrientation.ForwardForward, "rr" => SpadesLibraryOrientation.ReverseReverse, _ => SpadesLibraryOrientation.ForwardReverse };
            libs.Add(new SpadesPairedLibrary(l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(), orient, pairs, type));
        }
        return libs;
    }

    [Test]
    public void Diag()
    {
        string path = Environment.GetEnvironmentVariable("MP_CORPUS") ?? throw new InvalidOperationException("MP_CORPUS");
        int rows = 0, bad = 0;
        var sb = new System.Text.StringBuilder();
        foreach (string line in File.ReadLines(path))
        {
            var row = JsonDocument.Parse(line).RootElement;
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantS = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            SpadesPathExtendResult res;
            try
            {
                res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false,
                    new SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex });
            }
            catch (Exception ex) { sb.AppendLine($"row {row.GetProperty("id").GetInt32()} EXCEPTION {ex.GetType().Name}: {ex.Message}"); bad++; rows++; continue; }
            var got = CanonicalSorted(res.Contigs.Select(c => c.Sequence));
            var gotS = CanonicalSorted(res.Scaffolds.Select(c => c.Sequence));
            bool ok = got.SequenceEqual(want) && gotS.SequenceEqual(wantS);
            var logU = row.GetProperty("log").GetProperty("unique").EnumerateArray().Select(u => (Cut: u[0].GetInt32(), N: u[2].GetInt32(), L: u[3].GetInt64(), T: u[4].GetInt64())).ToList();
            var len = res.Distances.PairInfo.Edges.ToDictionary(e => e.Id, e => (long)e.Length);
            var gotU = res.UniqueEdgeStorages.Select(u => (Cut: u.MinLength, N: u.Edges.Count, L: u.Edges.Sum(e => len[e]), T: len.Values.Sum())).ToList();
            bool uok = logU.SequenceEqual(gotU);
            if (!uok) sb.AppendLine($"row {row.GetProperty("id").GetInt32()} UNIQUE got [{string.Join(";", gotU)}] want [{string.Join(";", logU)}]");
            if (!ok)
            {
                bad++;
                sb.AppendLine($"row {row.GetProperty("id").GetInt32()} {row.GetProperty("mode").GetString()} ks={string.Join(",", R11.Ks(row))} DIFF contigs {got.Count} vs {want.Count} [{string.Join(",", got.Select(x => x.Length))}] vs [{string.Join(",", want.Select(x => x.Length))}] scaff [{string.Join(",", gotS.Select(x => x.Length))}] vs [{string.Join(",", wantS.Select(x => x.Length))}] ctgOk={got.SequenceEqual(want)}");
            }
            rows++;
        }
        File.WriteAllText(Environment.GetEnvironmentVariable("MP_OUT") ?? "/tmp/mp_diag.txt", $"rows {rows} bad {bad}\n" + sb);
        Assert.That(rows, Is.GreaterThan(0));
    }
}
