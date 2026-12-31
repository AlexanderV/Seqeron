using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Tests.Contracts;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Real-server (stdio) contract of the disorder tools of Seqeron.Mcp.Analysis (batch B15, <c>DisorderPredictor</c>): the
/// server process starts, lists the documented tools and inputs, and every documented example returns a result that conforms
/// to the documented <c>outputSchema</c>. The examples of the tools that need third-party licensed parameter files name a
/// placeholder directory; they are run against <see cref="SyntheticDisorderTables"/> written for the test. Tools of other
/// batches that share the server are not part of this fixture.
/// </summary>
[TestFixture]
public sealed class StdioServerContractTests : StdioServerContractTestsBase
{
    private static readonly HashSet<string> DisorderTools = new(StringComparer.Ordinal)
    {
        "classify_disorder_flavor", "disorder_flavor_subregions", "disorder_propensity", "is_disorder_promoting",
        "predict_anchor2", "predict_disembl", "predict_disorder", "predict_globplot", "predict_iupred1",
        "predict_iupred2_glob", "predict_iupred2_long", "predict_iupred2_short", "predict_iupred3",
        "predict_iupred3_glob", "predict_iupred3_redox", "predict_low_complexity_seg", "predict_mobidb_lite_consensus",
        "predict_morfchibi", "predict_morfs", "predict_morfs_anchor2", "predict_disorder_metapredict", "predict_espritz",
        "predict_disorder_domains", "predict_plddt", "predict_foldindex", "predict_compositional_bias_flps", "predict_isunstruct", "predict_dynamine", "predict_ronn", "predict_efoldmine", "predict_psipred_single", "predict_disomine", "predict_disopred3", "predict_metapredict_all", "percent_disorder",
        "predict_disorder_metapredict_fasta", "predict_plddt_fasta",
    };

    private SyntheticDisorderTables _tables = null!;

    protected override string ServerAssemblyName => "Seqeron.Mcp.Analysis";

    protected override string DocsFolder => "analysis";

    protected override bool IncludesTool(string name) => DisorderTools.Contains(name);

    [OneTimeSetUp]
    public void WriteTables() => _tables = new SyntheticDisorderTables();

    [OneTimeTearDown]
    public void DeleteTables() => _tables.Dispose();

    protected override object PrepareInput(string tool, JsonElement input)
    {
        var arguments = JsonSerializer.Deserialize<Dictionary<string, JsonElement>>(input.GetRawText())!;
        string? directory = tool switch
        {
            "predict_anchor2" or "predict_morfs_anchor2" or "predict_iupred2_glob" or "predict_iupred2_long"
                or "predict_iupred2_short" or "predict_iupred3" or "predict_iupred3_glob" or "predict_iupred3_redox" => _tables.Iupred2a,
            "predict_iupred1" => _tables.Iupred1,
            "predict_disembl" => _tables.DisEmbl,
            "predict_morfchibi" => _tables.Mc2,
            "predict_espritz" => _tables.Espritz,
            _ => null,
        };
        var result = arguments.ToDictionary(p => p.Key, p => (object)p.Value);
        if (directory is not null && arguments.ContainsKey("parametersDirectory"))
            result["parametersDirectory"] = directory;
        if (tool == "predict_espritz")
            result["espritzDirectory"] = _tables.Espritz;
        if (tool is "predict_psipred_single" or "predict_disomine")
            result["psipredDirectory"] = _tables.Psipred;
        if (tool == "predict_disopred3")
        {
            result["dataDirectory"] = _tables.Disopred3Data;
            result["libraryDirectory"] = _tables.Disopred3Library;
        }
        if (tool is "predict_disorder_metapredict" or "predict_plddt" or "predict_metapredict_all" or "percent_disorder" or "predict_disorder_metapredict_fasta" or "predict_plddt_fasta" || (tool == "predict_disorder_domains" && arguments.ContainsKey("networkPath")))
            result["networkPath"] = _tables.Metapredict;
        return result;
    }

    [Test]
    public async Task PredictMoRFchibi_OverStdio_EqualsTheMc2OracleRow()
    {
        // mc2_synth_oracle.tsv row S10: MC2 lib.py (PyTorch) on the synthetic files written by Mc2SyntheticFiles.
        double[] expected =
        [
            0.732239842414856, 0.7292491793632507, 0.7714518308639526, 0.8418938517570496, 0.7928290367126465,
            0.7592204809188843, 0.8253244161605835, 0.7976164817810059, 0.7416691780090332, 0.7514374852180481,
        ];

        var r = await CallAsync("predict_morfchibi", new { sequence = "ACDEFGHIKL", parametersDirectory = _tables.Mc2 });

        var scores = r.GetProperty("scores").EnumerateArray().Select(v => v.GetDouble()).ToArray();
        Assert.That(scores, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(scores[i], Is.EqualTo(expected[i]).Within(2e-6), $"score[{i}]");
    }

    [Test]
    public async Task MissingLicensedFiles_AreReportedToTheClientAsArgumentErrors()
    {
        var message = await CallForErrorAsync("predict_iupred1", new { sequence = "MKVLAAGIVG", parametersDirectory = Path.Combine(_tables.Iupred1, "absent") });

        Assert.That(message, Does.Contain("IUPred 1.0"));
    }
}
