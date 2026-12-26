// ASSEMBLY-DBG-001 R35a: default and --sc SPAdes runs on read sets on which MismatchCorrection changes the graph: edge ids, the pairs counted afterwards and the contigs / scaffolds.
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_r35a_real.py -> TestData/Assembly/spades_r35a_real.jsonl.gz.

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-DBG-001")]
public class SequenceAssembler_SpadesCorrectedGraph_R35a_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_r35a_real.jsonl").ToArray();
    private static readonly int[] Ks = { 21, 33, 55 };

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select((r, i) => new TestCaseData(i).SetArgDisplayNames(r.GetProperty("case").GetString()!, r.GetProperty("mode").GetString()!));

    private static (List<string> Reads, SpadesPairedLibrary[] Libraries, SpadesAssemblyMode Mode) Input(JsonElement row)
        => (row.GetProperty("pairs").EnumerateArray().SelectMany(p => p.EnumerateArray().Select(s => s.GetString()!)).ToList(), new[] { new SpadesPairedLibrary(200) },
            row.GetProperty("mode").GetString() == "sc" ? SpadesAssemblyMode.SingleCell : SpadesAssemblyMode.Default);

    private static string Rc(string s) => Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(s);

    private static string[] Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(s => s.GetString()!).ToArray();

    [TestCaseSource(nameof(Cases))]
    public void PathExtend_AfterMismatchCorrection_EqualsSpades(int index)
    {
        var row = Rows[index];
        Assert.That(row.GetProperty("corrected").GetInt32(), Is.GreaterThan(0), "the case exercises MismatchCorrection");
        var (reads, libraries, mode) = Input(row);

        var result = AssembleDeBruijnSpadesPathExtend(reads, Ks, libraries, mode: mode);

        Assert.Multiple(() =>
        {
            Assert.That(result.Distances.PairInfo.Libraries[0].MappedPairs, Is.EqualTo(row.GetProperty("mapped").GetInt64()), "pairs aligned to long edges");
            Assert.That(result.Contigs.Select(c => c.Sequence).ToArray(), Is.EqualTo(Strings(row, "contigs")), "contigs.fasta");
            Assert.That(result.Scaffolds.Select(c => c.Sequence).ToArray(), Is.EqualTo(Strings(row, "scaffolds")), "scaffolds.fasta");
        });
    }

    [TestCaseSource(nameof(Cases))]
    public void CorrectedGraph_EdgeIds_EqualSpades(int index)
    {
        var row = Rows[index];
        var (reads, libraries, mode) = Input(row);
        var options = SpadesSimplificationOptions.ForMode(mode) with { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

        var port = SpadesFinalEdgeIds(reads, Ks, libraries, options, mode);

        // the GFA names every edge pair by one of its ids and gives that strand's sequence
        var byId = port.ToDictionary(e => e.Id, e => e.Seq);
        var expected = row.GetProperty("edges").EnumerateArray().Select(e => (Id: e[0].GetInt32(), Seq: e[1].GetString()!)).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(byId, Has.Count.EqualTo(expected.Count));
            foreach (var (id, seq) in expected)
                Assert.That(byId.TryGetValue(id, out var mine) && (mine == seq || mine == Rc(seq)), Is.True, $"edge {id}");
        });
    }
}
