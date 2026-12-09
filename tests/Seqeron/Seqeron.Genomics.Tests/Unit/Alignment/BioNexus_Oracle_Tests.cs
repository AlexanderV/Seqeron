using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP106 (F398, R15-7): <see cref="BioNexus"/> / <see cref="NexusTree"/> / <see cref="NexusStandardData"/> equal <c>Bio.Nexus.Nexus.Nexus</c> of Biopython 1.88 on the rows of TestData/Alignment/nexus_reader_oracle.jsonl.gz
/// (scripts/alignment/generate_nexus_reader_oracle.py): 330 generated NEXUS texts that parse (and the targeted defects) (data / characters / taxa / sets / trees / codons / unknown blocks, comments, quotes, interleaved and sequential matrices, matchchar,
/// parenthesised ambiguity codes, standard multistate data, charlabels / charstatelabels, sets and partitions, translate tables, trees) and 159 refusals; every attribute of the parsed object, the tree strings, the eight
/// <c>write_nexus_data</c> variants and the exception type and message of every refusal are compared.
/// </summary>
[TestFixture]
public class BioNexus_Oracle_Tests
{
    internal static List<JsonElement> Rows(string file = "nexus_reader_oracle.jsonl.gz")
    {
        string resource = "Seqeron.Genomics.Tests.TestData.Alignment." + file;
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is { Length: > 0 })
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    internal static JsonNode? Str(string? s) => s is null ? null : JsonValue.Create(s);

    internal static JsonArray List(IEnumerable<JsonNode?> items) => new([.. items]);

    private static JsonNode? Pairs<TV>(IEnumerable<KeyValuePair<string, TV>>? kv, Func<TV, JsonNode?> conv) => kv is null ? null : List(kv.Select(p => (JsonNode?)List([Str(p.Key), conv(p.Value)])));

    private static JsonNode? PairsL<TV>(IEnumerable<KeyValuePair<long, TV>>? kv, Func<TV, JsonNode?> conv) => kv is null ? null : List(kv.Select(p => (JsonNode?)List([JsonValue.Create(p.Key), conv(p.Value)])));

    private static JsonNode? Num(object? v) => v switch { null => null, double d => JsonValue.Create(d), string s => JsonValue.Create(s), _ => JsonValue.Create(v.ToString()) };

    private static JsonNode TreeSnapshot(NexusTree t)
    {
        JsonNode Node(int i)
        {
            var n = t.Node(i);
            return List([JsonValue.Create(i), n.Prev is { } p ? JsonValue.Create(p) : null, List(n.Succ.Select(s => (JsonNode?)JsonValue.Create(s))), Str(n.Data.Taxon), Num(n.Data.BranchLength), Num(n.Data.Support), Str(n.Data.Comment)]);
        }

        return new JsonObject
        {
            ["name"] = Str(t.Name), ["weight"] = t.Weight, ["rooted"] = t.Rooted, ["root"] = t.Root,
            ["terminals"] = List(t.GetTerminals().Select(i => (JsonNode?)JsonValue.Create(i))),
            ["nodes"] = List(t.AllIds().Select(i => (JsonNode?)Node(i))),
            ["plain"] = t.ToString(), ["full"] = t.ToNexusString(plain: false), ["support"] = t.ToNexusString(supportAsBranchLengths: true), ["blen"] = t.ToNexusString(branchLengthsOnly: true),
            ["newick"] = t.ToNexusString(plainNewick: true, plain: false), ["left"] = t.ToNexusString(plain: false, ladderize: "left"), ["right"] = t.ToNexusString(plainNewick: true, ladderize: "RIGHT"),
            ["counts"] = List(t.AllIds().Select(i => (JsonNode?)JsonValue.Create(t.CountTerminals(i)))),
        };
    }

    internal static JsonNode Snapshot(BioNexus n)
    {
        JsonNode? Opts(NexusCommandLine c) => c.Text is not null ? JsonValue.Create(c.Text) : Pairs(c.Options, v => Str(v));
        JsonNode? Symbols() => n.Symbols switch { null => null, string s => JsonValue.Create(s), List<string> l => List(l.Select(x => (JsonNode?)JsonValue.Create(x))), _ => null };
        JsonNode? Sub<T>(IReadOnlyList<KeyValuePair<string, IReadOnlyList<T>>> list, Func<T, JsonNode?> conv) => Pairs(list, v => List(v.Select(conv)));
        return new JsonObject
        {
            ["ntax"] = JsonValue.Create((double)n.Ntax), ["nchar"] = JsonValue.Create((double)n.Nchar),
            ["unaltered_taxlabels"] = List(n.UnalteredTaxLabels.Select(Str)), ["taxlabels"] = List(n.TaxLabels.Select(Str)),
            ["charlabels"] = PairsL(n.GetCharLabels(), v => Str(v)), ["statelabels"] = PairsL(n.GetStateLabels(), v => List(v.Select(Str))),
            ["datatype"] = n.DataType, ["respectcase"] = n.RespectCase, ["missing"] = n.Missing, ["gap"] = n.Gap, ["symbols"] = Symbols(), ["equate"] = Str(n.Equate), ["matchchar"] = Str(n.MatchChar),
            ["labels"] = Str(n.Labels), ["transpose"] = n.Transpose, ["interleave"] = n.Interleave, ["tokens"] = n.Tokens,
            ["eliminate"] = Pairs(n.GetEliminate(), v => Str(v)), ["matrix"] = Pairs(n.GetMatrix(), v => Str(v)),
            ["unknown_blocks"] = List(n.UnknownBlocks.Select(b => (JsonNode?)List([Str(b.Title), List(b.RawLines!.Select(Str))]))),
            ["taxsets"] = Sub(n.TaxSets, Str), ["charsets"] = Sub(n.CharSets, v => JsonValue.Create(v)),
            ["charpartitions"] = List(n.CharPartitions.Select(p => (JsonNode?)List([Str(p.Key), Sub(p.Value, v => JsonValue.Create(v))]))),
            ["taxpartitions"] = List(n.TaxPartitions.Select(p => (JsonNode?)List([Str(p.Key), Sub(p.Value, Str)]))),
            ["translate"] = PairsL(n.GetTranslate(), v => Str(v)),
            ["structured"] = List(n.Structured.Select(b => (JsonNode?)List([Str(b.Title), List(b.CommandLines.Select(c => (JsonNode?)new JsonObject { ["command"] = c.Command, ["options"] = Opts(c) }))]))),
            ["set"] = Pairs(n.GetSet(), v => Str(v)), ["options"] = Pairs(n.GetOptions(), v => Str(v)), ["codonposset"] = Str(n.CodonPosSet), ["filename"] = n.Filename,
            ["trees"] = List(n.Trees.Select(t => (JsonNode?)TreeSnapshot(t))),
        };
    }

    internal static JsonNode? Normalize(JsonNode? node)
    {
        switch (node)
        {
            case JsonObject o:
                var result = new JsonObject();
                foreach (var kv in o.OrderBy(k => k.Key, StringComparer.Ordinal))
                    result[kv.Key] = Normalize(kv.Value);
                return result;
            case JsonArray a:
                return new JsonArray([.. a.Select(Normalize)]);
            case JsonValue v when v.GetValueKind() == JsonValueKind.Number:
                return JsonValue.Create(double.Parse(v.ToJsonString(), System.Globalization.CultureInfo.InvariantCulture));
            case null:
                return null;
            default:
                return node.DeepClone();
        }
    }

    internal static string WriteVariant(BioNexus n, int variant) => (variant switch
    {
        0 => n.WriteNexusData(),
        1 => n.WriteNexusData(interleave: true),
        2 => n.WriteNexusData(interleave: true, blockSize: 7),
        3 => n.WriteNexusData(exclude: n.Nchar > 3 ? [0, 2] : [0]),
        4 => n.WriteNexusData(interleaveByPartition: n.CharPartitions.Count > 0 ? n.CharPartitions[0].Key : "nope"),
        5 => n.WriteNexusData(mrBayes: true, omitNexus: true, comment: "hello"),
        6 => n.WriteNexusData(codonsBlock: false),
        _ => n.WriteNexusData(delete: n.TaxLabels.Take(1).ToList()),
    }) ?? "";

    // UnicodeEncodeError is a ValueError of Python (the .NET side raises ArgumentException for both)
    internal static string Canonical(string type) => type == "UnicodeEncodeError" ? "ValueError" : type;

    internal static string PythonType(Exception e) => e switch
    {
        PythonStopIterationException => "StopIteration",
        PythonTypeErrorException => "TypeError",
        PythonIndexErrorException => "IndexError",
        PythonAttributeErrorException => "AttributeError",
        PythonKeyErrorException => "KeyError",
        PythonRuntimeErrorException => "RuntimeError",
        DirectoryNotFoundException => "FileNotFoundError",
        KeyNotFoundException => "KeyError",
        NexusException => "NexusError",
        NexusTreeException => "TreeError",
        InvalidOperationException => "AssertionError",
        ArgumentException => "ValueError",
        _ => e.GetType().Name,
    };

    [Test]
    public void BioNexus_EqualsBiopythonNexus_OnTheOracleTexts()
    {
        var rows = Rows();
        Assert.That(rows.Count(r => r.GetProperty("result").GetProperty("kind").GetString() == "ok"), Is.GreaterThanOrEqualTo(330));
        Assert.That(rows.Count(r => r.GetProperty("result").GetProperty("kind").GetString() == "error"), Is.GreaterThanOrEqualTo(100));
        var failures = new List<string>();
        foreach (var row in rows)
        {
            string text = row.GetProperty("text").GetString()!;
            var expected = row.GetProperty("result");
            BioNexus? parsed = null;
            Exception? error = null;
            try
            {
                parsed = new BioNexus(text, fromHandle: true);
            }
            catch (Exception e)
            {
                error = e;
            }

            int id = row.GetProperty("id").GetInt32();
            if (expected.GetProperty("kind").GetString() == "error")
            {
                string type = Canonical(expected.GetProperty("type").GetString()!);
                string message = expected.GetProperty("message").GetString()!;
                if (error is null)
                    failures.Add($"row {id}: expected {type}: {message}, parsed");
                else if (PythonType(error) != type || error.Message != message)
                    failures.Add($"row {id}: expected {type}: {message} / got {PythonType(error)}: {error.Message}");
                continue;
            }

            if (error is not null)
            {
                failures.Add($"row {id}: expected a parse, got {PythonType(error)}: {error.Message}");
                continue;
            }

            var want = Normalize(JsonNode.Parse(expected.GetProperty("nexus").GetRawText()));
            var got = Normalize(Snapshot(parsed!));
            if (!JsonNode.DeepEquals(want, got))
            {
                failures.Add($"row {id}: attributes differ: {FirstDifference(want, got, "")}");
                continue;
            }

            CheckAlignParse(id, text, expected.GetProperty("align"), failures);
            var writes = expected.GetProperty("write").EnumerateArray().ToList();
            for (int v = 0; v < writes.Count; v++)
            {
                string? text2 = null;
                Exception? writeError = null;
                try
                {
                    text2 = WriteVariant(parsed!, v);
                }
                catch (Exception e)
                {
                    writeError = e;
                }

                var w = writes[v];
                if (w.GetProperty("kind").GetString() == "text")
                {
                    if (writeError is not null || text2 != w.GetProperty("value").GetString())
                        failures.Add($"row {id}: write variant {v} differs: {(writeError is null ? "text" : PythonType(writeError) + ": " + writeError.Message)}");
                }
                else if (writeError is null || PythonType(writeError) != Canonical(w.GetProperty("type").GetString()!) || writeError.Message != w.GetProperty("message").GetString())
                {
                    failures.Add($"row {id}: write variant {v}: expected {w.GetProperty("type").GetString()}: {w.GetProperty("message").GetString()} / got {(writeError is null ? "text" : PythonType(writeError) + ": " + writeError.Message)}");
                }
            }
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(25)) + $"\n({failures.Count} rows differ)");
    }

    // Bio.Align.parse(handle, "nexus") on the same text: AlignmentFormats.Parse gives the rows, ids and molecule types (or the same refusal)
    private static void CheckAlignParse(int id, string text, JsonElement expected, List<string> failures)
    {
        IReadOnlyList<BioAlignment>? alignments = null;
        Exception? error = null;
        try
        {
            alignments = AlignmentFormats.Parse(text, AlignmentFileFormat.Nexus);
        }
        catch (Exception e)
        {
            error = e;
        }

        if (expected.ValueKind == JsonValueKind.Null)
        {
            if (error is not null || alignments!.Count != 0)
                failures.Add($"row {id}: Align.parse found no alignment, got {(error is null ? alignments!.Count + " alignment(s)" : error.Message)}");
            return;
        }

        if (expected.GetProperty("kind").GetString() == "error")
        {
            string type = expected.GetProperty("type").GetString()!;
            string message = expected.GetProperty("message").GetString()!;
            bool sameType = error is not null && (type == "ValueError" ? error is FormatException || PythonType(error) == "ValueError" : PythonType(error) == Canonical(type));
            if (!sameType || error!.Message != message)
                failures.Add($"row {id}: Align.parse expected {type}: {message} / got {(error is null ? "an alignment" : PythonType(error) + ": " + error.Message)}");
            return;
        }

        if (error is not null || alignments!.Count != 1)
        {
            failures.Add($"row {id}: Align.parse expected an alignment, got {(error is null ? alignments!.Count + " alignment(s)" : error.Message)}");
            return;
        }

        var a = alignments[0];
        var printed = expected.GetProperty("printed").EnumerateArray().Select(x => x.GetString()!).ToList();
        var rows = expected.GetProperty("rows").EnumerateArray().ToList();
        string? molecule = expected.GetProperty("molecule_type").GetString();
        bool same = a.Records.Count == rows.Count
            && a.Records.Select((r, i) => r.Id == rows[i][0].GetString() && r.Row == printed[i] && r.Row.Replace("-", "", StringComparison.Ordinal) == rows[i][1].GetString()).All(x => x)
            && a.Records.All(r => (r.Annotations.TryGetPropertyValue("molecule_type", out var m) ? m?.GetValue<string>() : null) == molecule);
        if (!same)
            failures.Add($"row {id}: Align.parse rows differ");
    }

    internal static string FirstDifference(JsonNode? a, JsonNode? b, string path)
    {
        if (a is JsonObject oa && b is JsonObject ob)
        {
            foreach (var kv in oa)
            {
                string d = ob.TryGetPropertyValue(kv.Key, out var other) ? FirstDifference(kv.Value, other, path + "/" + kv.Key) : "";
                if (d.Length > 0)
                    return d;
            }

            return "";
        }

        if (a is JsonArray aa && b is JsonArray ab)
        {
            if (aa.Count != ab.Count)
                return $"{path}: length {aa.Count} vs {ab.Count}: {aa.ToJsonString()} / {ab.ToJsonString()}";
            for (int i = 0; i < aa.Count; i++)
            {
                string d = FirstDifference(aa[i], ab[i], path + "/" + i);
                if (d.Length > 0)
                    return d;
            }

            return "";
        }

        return JsonNode.DeepEquals(a, b) ? "" : $"{path}: {a?.ToJsonString()} vs {b?.ToJsonString()}";
    }
}
