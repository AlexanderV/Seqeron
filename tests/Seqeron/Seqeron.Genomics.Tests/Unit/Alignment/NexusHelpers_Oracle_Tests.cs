using System.Numerics;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using PythonRandom = Seqeron.Genomics.Alignment.PythonRandom;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108 (F401, R15-7a items 1, 2 and 6): the analysis helpers of <c>Bio.Nexus.Nexus.Nexus</c> (Biopython 1.88) on the rows of TestData/Alignment/nexus_helpers_oracle.jsonl.gz
/// (scripts/alignment/generate_nexus_helpers_oracle.py, generated twice and compared): <c>constant</c>, <c>cstatus</c>, <c>weighted_stepmatrix</c>, <c>crop_matrix</c>, <c>bootstrap</c> (the Mersenne Twister of
/// <c>random.seed(n)</c> + <c>randint</c>), <c>export_phylip</c>, <c>export_fasta</c> (330 generated NEXUS texts each, with deleted taxa, excluded sites, gap modes, cropped and empty matrices, out-of-range sites and unknown taxa),
/// <c>StepMatrix</c> by itself, <c>combine</c> (all rows end in the RuntimeError of the dictionary that is renamed while it is iterated, or combine; the CPython 3.13 iterator is emulated), a NEXUS command that is named like an attribute of the
/// class (<c>_init__</c>, <c>get_indices</c>, <c>resolve</c>, <c>__dir__</c> ...), and the texts for which the reference does not terminate (an unterminated quote in a matrix row, a match character that stands in the first row; the oracle form
/// of such a case is "three runs hit the 0.6 s / 3 GiB limit and the repaired text returns").
/// </summary>
[TestFixture]
public class NexusHelpers_Oracle_Tests
{
    private const string File = "nexus_helpers_oracle.jsonl.gz";

    private static List<JsonElement> Group(string group) => BioNexus_Oracle_Tests.Rows(File).Where(r => r.GetProperty("group").GetString() == group).ToList();

    private static JsonNode Ok(JsonNode? value) => new JsonObject { ["kind"] = "ok", ["value"] = value };

    private static string TypeOf(Exception e) => e switch
    {
        DivideByZeroException => "ZeroDivisionError",
        OverflowException => "OverflowError",
        _ => BioNexus_Oracle_Tests.Canonical(BioNexus_Oracle_Tests.PythonType(e)),
    };

    private static JsonNode Outcome(Func<JsonNode?> go)
    {
        try
        {
            return Ok(go());
        }
        catch (Exception e) when (e is not PythonNonTerminationException)
        {
            return new JsonObject { ["kind"] = "error", ["type"] = TypeOf(e), ["message"] = e.Message };
        }
    }

    private static JsonNode? Normalized(JsonNode? node) => BioNexus_Oracle_Tests.Normalize(node);

    private static void Compare(List<string> failures, JsonElement row, JsonNode actual)
    {
        var expected = JsonNode.Parse(row.GetProperty("result").GetRawText());
        string difference = BioNexus_Oracle_Tests.FirstDifference(Normalized(expected), Normalized(actual), "");
        if (difference.Length > 0)
            failures.Add($"row {row.GetProperty("id").GetInt32()}: {difference}");
    }

    private static void Finish(List<string> failures, int rows, int minimum = 300)
    {
        Assert.That(rows, Is.GreaterThanOrEqualTo(minimum));
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows} rows)");
    }

    private static List<string> Strings(JsonElement e) => [.. e.EnumerateArray().Select(x => x.GetString()!)];

    private static List<long> Longs(JsonElement e) => [.. e.EnumerateArray().Select(x => x.GetInt64())];

    private static BioNexus Parse(JsonElement row) => new(row.GetProperty("text").GetString(), fromHandle: true);

    private static JsonNode Matrix(NexusMatrix m) => new JsonArray([.. m.Items.Select(r => (JsonNode?)new JsonArray(r.Taxon, r.Sequence, r.PythonType))]);

    private static void Apply(BioNexus nx, JsonElement args)
    {
        if (args.TryGetProperty("gapmode", out var g) && g.ValueKind == JsonValueKind.String)
            nx.SetOption("gapmode", g.GetString());
    }

    private static NexusMatrix? MatrixArgument(BioNexus nx, JsonElement args)
    {
        switch (args.GetProperty("matrix").GetString())
        {
            case "cropped":
                return nx.CropMatrix(null, Strings(args.GetProperty("crop_delete")), Longs(args.GetProperty("crop_exclude")));
            case "empty":
                return NexusMatrix.FromSequences([]);
            default:
                return null;
        }
    }

    [Test]
    public void Constant_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("constant");
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                Apply(nx, args);
                var result = nx.Constant(MatrixArgument(nx, args), Strings(args.GetProperty("delete")), Longs(args.GetProperty("exclude")));
                return result is null ? null : new JsonArray([.. result.Select(x => (JsonNode?)x)]);
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void CStatus_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("cstatus");
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                Apply(nx, args);
                var result = nx.CStatus(args.GetProperty("site").GetInt64(), Strings(args.GetProperty("delete")), args.GetProperty("narrow").GetBoolean());
                return result is null ? null : new JsonArray([.. result.Select(x => (JsonNode?)x)]);
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void WeightedStepMatrix_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("stepmatrix");
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                Apply(nx, args);
                return nx.WeightedStepMatrix(args.GetProperty("name").GetString()!, Longs(args.GetProperty("exclude")), Strings(args.GetProperty("delete")));
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void CropMatrix_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("crop");
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                var matrix = args.GetProperty("matrix").GetString() == "empty" ? NexusMatrix.FromSequences([]) : null;
                var exclude = args.GetProperty("exclude_kind").GetString() == "default" ? null : Longs(args.GetProperty("exclude"));
                return Matrix(nx.CropMatrix(matrix, Strings(args.GetProperty("delete")), exclude));
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void Bootstrap_EqualsBiopython_WithTheMersenneTwisterOfRandomSeed()
    {
        var failures = new List<string>();
        var rows = Group("bootstrap");
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                var random = new PythonRandom(BigInteger.Parse(args.GetProperty("seed").GetRawText()));
                var matrix = args.GetProperty("matrix").GetString() == "empty" ? NexusMatrix.FromSequences([]) : null;
                return Matrix(nx.Bootstrap(random, matrix, Strings(args.GetProperty("delete")), Longs(args.GetProperty("exclude"))));
            }));
        }

        Finish(failures, rows.Count);
    }

    private static void ExportRows(string group, bool phylip)
    {
        var failures = new List<string>();
        var rows = Group(group);
        foreach (var row in rows)
        {
            var args = row.GetProperty("args");
            Compare(failures, row, Outcome(() =>
            {
                var nx = Parse(row);
                nx.Filename = row.GetProperty("filename").GetString()!;
                string directory = Path.Combine(Path.GetTempPath(), "nexus_export_" + Guid.NewGuid().ToString("N"));
                Directory.CreateDirectory(directory);
                try
                {
                    string? target = args.GetProperty("explicit").GetBoolean() ? (phylip ? "out.phy" : "out.fas") : null;
                    string name = phylip ? nx.ExportPhylip(target, directory) : nx.ExportFasta(target, args.GetProperty("width").GetInt32(), directory);
                    return new JsonObject { ["name"] = name, ["text"] = System.IO.File.ReadAllText(Path.Combine(directory, name)) };
                }
                finally
                {
                    Directory.Delete(directory, true);
                }
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void ExportPhylip_EqualsBiopython() => ExportRows("export_phylip", phylip: true);

    [Test]
    public void ExportFasta_EqualsBiopython() => ExportRows("export_fasta", phylip: false);

    [Test]
    public void StepMatrix_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("stepmatrix_class");
        foreach (var row in rows)
        {
            Compare(failures, row, Outcome(() =>
            {
                var symbols = row.GetProperty("symbols");
                string? gap = row.GetProperty("gap").ValueKind == JsonValueKind.Null ? null : row.GetProperty("gap").GetString();
                var m = symbols.ValueKind == JsonValueKind.String ? new NexusStepMatrix(symbols.GetString()!, gap) : new NexusStepMatrix(Strings(symbols), gap);
                var outs = new JsonArray();
                foreach (var op in row.GetProperty("ops").EnumerateArray())
                {
                    string kind = op[0].GetString()!;
                    switch (kind)
                    {
                        case "add":
                            m.Add(op[1].GetString()!, op[2].GetString()!, op[3].GetDouble());
                            outs.Add(null);
                            break;
                        case "set":
                            m.Set(op[1].GetString()!, op[2].GetString()!, op[3].GetDouble());
                            outs.Add(null);
                            break;
                        case "sum":
                            outs.Add(m.Sum());
                            break;
                        case "transformation":
                            m.Transformation();
                            outs.Add(null);
                            break;
                        case "weighting":
                            m.Weighting();
                            outs.Add(null);
                            break;
                        default:
                            outs.Add(op.GetArrayLength() > 1 ? m.Print(op[1].GetString()!) : m.Print());
                            break;
                    }
                }

                return new JsonObject
                {
                    ["outs"] = outs,
                    ["data"] = new JsonArray([.. m.Data.Select(kv => (JsonNode?)new JsonArray(kv.Key, kv.Value))]),
                    ["symbols"] = new JsonArray([.. m.Symbols.Select(s => (JsonNode?)s)]),
                };
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void Combine_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Group("combine");
        foreach (var row in rows)
        {
            Compare(failures, row, Outcome(() =>
            {
                var pairs = row.GetProperty("texts").EnumerateArray().Select(t => new KeyValuePair<string, BioNexus>(t[0].GetString()!, new BioNexus(t[1].GetString(), fromHandle: true))).ToList();
                var combined = BioNexus.Combine(pairs);
                if (combined is null)
                    return new JsonObject { ["combined"] = null };
                var write = new JsonArray();
                for (int v = 0; v < 8; v++)
                {
                    try
                    {
                        write.Add(new JsonObject { ["kind"] = "text", ["value"] = BioNexus_Oracle_Tests.WriteVariant(combined, v) });
                    }
                    catch (Exception e)
                    {
                        write.Add(new JsonObject { ["kind"] = "error", ["type"] = TypeOf(e), ["message"] = e.Message });
                    }
                }

                return new JsonObject { ["combined"] = BioNexus_Oracle_Tests.Snapshot(combined), ["write"] = write };
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void DictionaryRenamedWhileIterated_EqualsCPython313()
    {
        var failures = new List<string>();
        var rows = Group("dict_mutation");
        foreach (var row in rows)
        {
            Compare(failures, row, Outcome(() =>
            {
                var (error, keys) = PythonDictIteration.RenameWithPrefix(Strings(row.GetProperty("keys")), row.GetProperty("name").GetString()!);
                return new JsonObject { ["error"] = error, ["keys"] = new JsonArray([.. keys.Select(k => (JsonNode?)k)]) };
            }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void CommandNamedLikeAnInternalHelper_IsHandledAsBiopythonDoes()
    {
        var failures = new List<string>();
        var rows = Group("helper_command");
        Assert.That(rows.Select(r => r.GetProperty("command").GetString()).Distinct().Count(), Is.GreaterThanOrEqualTo(60));
        foreach (var row in rows)
        {
            Compare(failures, row, Outcome(() => new JsonObject { ["nexus"] = BioNexus_Oracle_Tests.Snapshot(Parse(row)) }));
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void TextsForWhichTheReferenceDoesNotTerminate_RaiseTheNonTerminationException_AndTheRepairedTextReturns()
    {
        var failures = new List<string>();
        var rows = Group("nonterminating");
        foreach (var row in rows)
        {
            int id = row.GetProperty("id").GetInt32();
            Assert.That(row.GetProperty("limit_hits").GetInt32(), Is.EqualTo(3));
            try
            {
                _ = new BioNexus(row.GetProperty("text").GetString(), fromHandle: true);
                failures.Add($"row {id} ({row.GetProperty("kind").GetString()}): returned");
            }
            catch (PythonNonTerminationException)
            {
                // the reference never returns either
            }
            catch (Exception e)
            {
                failures.Add($"row {id}: {e.GetType().Name}: {e.Message}");
            }

            try
            {
                _ = new BioNexus(row.GetProperty("control_text").GetString(), fromHandle: true);
            }
            catch (PythonNonTerminationException)
            {
                failures.Add($"row {id}: the control text does not terminate");
            }
            catch (Exception)
            {
                // the control text may be refused with an ordinary exception
            }
        }

        Finish(failures, rows.Count);
    }
}
