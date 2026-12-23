using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Tests.Contracts;

namespace Seqeron.Mcp.Phylogenetics.Tests;

/// <summary>
/// Real-server (stdio) contract of Seqeron.Mcp.Phylogenetics: start-up, tools/list, tools/call and the
/// JSON form of non-finite results (null plus a status; JSON has no NaN / Infinity).
/// </summary>
[TestFixture]
public sealed class StdioServerContractTests : StdioServerContractTestsBase
{
    protected override string ServerAssemblyName => "Seqeron.Mcp.Phylogenetics";

    protected override string DocsFolder => "phylogenetics";

    [TestCase("----", "NNNN", "PDistance", "undefined")]
    [TestCase("----", "NNNN", "JukesCantor", "undefined")]
    [TestCase("----", "NNNN", "Kimura2Parameter", "undefined")]
    [TestCase("", "", "JukesCantor", "undefined")]
    [TestCase("AAAA", "CCCC", "JukesCantor", "saturated")]
    [TestCase("AAAA", "CCCC", "Kimura2Parameter", "saturated")]
    public async Task PairwiseDistance_NonFinite_IsNullWithStatus(string seq1, string seq2, string method, string status)
    {
        var r = await CallAsync("pairwise_distance", new { seq1, seq2, method });

        Assert.Multiple(() =>
        {
            Assert.That(r.GetProperty("distance").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(r.GetProperty("status").GetString(), Is.EqualTo(status));
        });
    }

    [Test]
    public async Task PairwiseDistance_Finite_IsOk()
    {
        var r = await CallAsync("pairwise_distance", new { seq1 = "----", seq2 = "NNNN", method = "Hamming" });

        Assert.Multiple(() =>
        {
            Assert.That(r.GetProperty("distance").GetDouble(), Is.Zero);
            Assert.That(r.GetProperty("status").GetString(), Is.EqualTo("ok"));
        });
    }

    [Test]
    public async Task DistanceMatrix_NonFiniteCells_AreNullAndListed()
    {
        // rows: 0 vs 1 differ at every site (saturated); row 2 is all gaps (no comparable site).
        var r = await CallAsync("distance_matrix", new { alignedSequences = new[] { "AAAA", "CCCC", "----" } });
        var matrix = r.GetProperty("matrix");
        var pairs = r.GetProperty("nonFinitePairs").EnumerateArray()
            .Select(p => (p.GetProperty("row").GetInt32(), p.GetProperty("column").GetInt32(), p.GetProperty("status").GetString()))
            .ToList();

        Assert.Multiple(() =>
        {
            Assert.That(matrix[0][0].GetDouble(), Is.Zero);
            Assert.That(matrix[0][1].ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(matrix[1][0].ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(pairs, Is.EqualTo(new[] { (0, 1, "saturated"), (0, 2, "undefined"), (1, 2, "undefined") }));
        });
    }

    [TestCase("(A:1,B:1);", "A", "Z", "undefined")]
    [TestCase("(A:1,B:1);", "Z", "Z", "undefined")]
    [TestCase("(A:1e308,B:1e308);", "A", "B", "overflow")]
    public async Task PatristicDistance_NonFinite_IsNullWithStatus(string newick, string taxon1, string taxon2, string status)
    {
        var r = await CallAsync("patristic_distance", new { newick, taxon1, taxon2 });

        Assert.Multiple(() =>
        {
            Assert.That(r.GetProperty("distance").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(r.GetProperty("status").GetString(), Is.EqualTo(status));
        });
    }

    [Test]
    public async Task TreeLengthOverflow_IsNull()
    {
        var length = await CallAsync("tree_length", new { newick = "(A:1e308,B:1e308);" });
        var parsed = await CallAsync("parse_newick", new { newick = "(A:1e308,B:1e308);" });

        Assert.Multiple(() =>
        {
            Assert.That(length.GetProperty("length").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(parsed.GetProperty("totalLength").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(parsed.GetProperty("leafCount").GetInt32(), Is.EqualTo(2));
        });
    }

    [Test]
    public async Task DocumentedErrorMessages_ReachTheClient()
    {
        // Wrapper ArgumentException, library ArgumentException and library FormatException.
        var method = await CallForErrorAsync("pairwise_distance", new { seq1 = "A", seq2 = "A", method = "x" });
        var taxa = await CallForErrorAsync("build_tree_from_matrix", new
        {
            taxa = new[] { "a", "a" },
            distanceMatrix = new[] { new[] { 0.0, 1.0 }, new[] { 1.0, 0.0 } },
        });
        var newick = await CallForErrorAsync("parse_newick", new { newick = "(A:,B);" });

        Assert.Multiple(() =>
        {
            Assert.That(method, Does.Contain("Unknown distance method: 'x'."));
            Assert.That(taxa, Does.Contain("Taxon names must be unique."));
            Assert.That(newick, Does.Contain("branch length"));
        });
    }
}
