using System.Text;
using System.Text.Json.Nodes;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 R15-15): <see cref="ParasailFunction"/> (the functions of parasail by name: scalar, scan, striped, anti-diagonal, blocked, banded; 8 / 16 / 32 / 64 bits and _sat), <see cref="ParasailTrace"/>
/// (CIGAR, traceback rows, parasail_traceback_generic), <see cref="ParasailMatrix"/> and <see cref="ParasailAlignerProgram"/> against the library of parasail 1.3.4, the program parasail_aligner 2.6.2 and, for the NEON
/// and AltiVec names, aarch64 / ppc64le builds of parasail 2.6.2 under qemu; <c>scripts/alignment/generate_parasail_library_oracle.py</c>, <c>generate_parasail_cross_oracle.py</c>.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class ParasailLibrary_Oracle_Tests
{
    private static List<JsonObject> Load(string file)
    {
        string name = "Seqeron.Genomics.Tests.TestData.Alignment." + file;
        using var stream = TestDataResource.Open(name) ?? throw new InvalidOperationException(name);
        using var reader = new StreamReader(stream);
        var list = new List<JsonObject>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            list.Add((JsonObject)JsonNode.Parse(line)!);
        return list;
    }

    private static int[] Ints(JsonNode n) => n.AsArray().Select(x => x!.GetValue<int>()).ToArray();

    private static ParasailMatrix MatrixOf(JsonObject spec)
    {
        if (spec["name"] is { } name)
            return ParasailMatrix.Builtin(name.GetValue<string>());
        if (spec["pssm"] is JsonObject p)
            return ParasailMatrix.CreatePssm(p["alphabet"]!.GetValue<string>(), Ints(p["values"]!), p["length"]!.GetValue<int>());
        if (spec["file"] is { } file)
            return ParasailMatrix.Parse(file.GetValue<string>());
        return ParasailMatrix.CreateWithWildcard(spec["alphabet"]!.GetValue<string>(), spec["match"]!.GetValue<int>(), spec["mismatch"]!.GetValue<int>());
    }

    private static Dictionary<string, object?> Run(JsonObject c)
    {
        var function = ParasailFunction.Parse(c["fn"]!.GetValue<string>());
        ParasailEndGaps? ends = null;
        if (c["flags"] is JsonArray f)
            ends = new ParasailEndGaps(Ints(f)[0] != 0, Ints(f)[1] != 0, Ints(f)[2] != 0, Ints(f)[3] != 0);
        var r = function.Run(c["s1"]!.GetValue<string>(), c["s2"]!.GetValue<string>(), c["open"]!.GetValue<int>(), c["gap"]!.GetValue<int>(), MatrixOf((JsonObject)c["matrix"]!), ends,
            bandWidth: c["band"]?.GetValue<int>() ?? 0);
        var o = new Dictionary<string, object?> { ["score"] = r.Score, ["eq"] = r.EndQuery, ["er"] = r.EndReference, ["sat"] = r.Saturated };
        if (r.Matches is not null)
        {
            o["m"] = r.Matches;
            o["s"] = r.Similar;
            o["l"] = r.Length;
        }

        static int[]? Flat(int[,]? t) => t?.Cast<int>().ToArray();
        if (r.Tables is { } t)
        {
            o["table"] = Flat(t.Score);
            o["mt"] = Flat(t.Matches);
            o["st"] = Flat(t.Similar);
            o["lt"] = Flat(t.Length);
        }

        if (r.RowCol is { } rc)
        {
            o["row"] = rc.ScoreRow;
            o["col"] = rc.ScoreColumn;
            o["mr"] = rc.MatchesRow;
            o["mc"] = rc.MatchesColumn;
            o["sr"] = rc.SimilarRow;
            o["sc"] = rc.SimilarColumn;
            o["lr"] = rc.LengthRow;
            o["lc"] = rc.LengthColumn;
        }

        if (r.Trace is { } trace)
        {
            var cigar = trace.GetCigar();
            o["cigar"] = cigar?.ToString();
            o["bq"] = cigar?.BeginQuery;
            o["br"] = cigar?.BeginReference;
            var tb = trace.GetTraceback();
            o["tb"] = tb is null ? null : new[] { tb.Query, tb.Comparison, tb.Reference };
            if (c["text"] is JsonArray x)
                o["text"] = trace.Format(x[0]!.GetValue<string>(), x[1]!.GetValue<string>(), r.Score, width: x[2]!.GetValue<int>(), nameWidth: x[3]!.GetValue<int>(), statistics: x[4]!.GetValue<int>() != 0, integerWidth: x[5]!.GetValue<int>());
        }

        return o;
    }

    private static string Text(object? value) => value switch
    {
        null => "null",
        int[] a => "[" + string.Join(",", a) + "]",
        string[] a => string.Join("\n", a),
        _ => Convert.ToString(value, System.Globalization.CultureInfo.InvariantCulture)!,
    };

    private static string Text(JsonNode? value) => value switch
    {
        null => "null",
        JsonArray a when a.Count > 0 && a[0]!.GetValueKind() == System.Text.Json.JsonValueKind.String => string.Join("\n", a.Select(x => x!.GetValue<string>())),
        JsonArray a => "[" + string.Join(",", a.Select(x => x!.GetValue<int>())) + "]",
        JsonValue v when v.GetValueKind() == System.Text.Json.JsonValueKind.String => v.GetValue<string>(),
        _ => value.ToJsonString() switch { "true" => "True", "false" => "False", var s => s },
    };

    [Test]
    public void Functions_Cigar_Traceback_EqualParasail()
    {
        // the second file holds the NEON and AltiVec functions (generate_parasail_cross_oracle.py)
        var records = Load("parasail_library_oracle.jsonl").Concat(Load("parasail_cross_oracle.jsonl")).Where(r => r["case"] is not null).ToList();
        var different = new List<string>();
        int values = 0, traced = 0;
        foreach (var record in records)
        {
            var c = (JsonObject)record["case"]!;
            var actual = Run(c);
            traced += actual.ContainsKey("cigar") ? 1 : 0;
            foreach (var (key, expected) in (JsonObject)record["expected"]!)
            {
                values++;
                string e = Text(expected), a = actual.TryGetValue(key, out var v) ? Text(v) : "null";
                if (e != a)
                    different.Add($"{c.ToJsonString()} {key}: parasail {e}, port {a}");
            }
        }

        TestContext.Out.WriteLine($"{records.Count} calls, {traced} with a traceback, {values} values");
        Assert.That(records, Has.Count.GreaterThan(3000));
        Assert.That(different, Is.Empty, string.Join("\n", different.Take(5)));
    }

    [Test]
    public void Matrices_BuiltInAndFiles_EqualParasail()
    {
        var records = Load("parasail_library_oracle.jsonl").Where(r => r["case"] is null).ToList();
        int refused = 0;
        foreach (var record in records)
        {
            var spec = (JsonObject)record["matrix"]!;
            if (record["expected"] is not JsonObject e)
            {
                Assert.Throws<FormatException>(() => MatrixOf(spec), spec.ToJsonString());
                refused++;
                continue;
            }

            var m = MatrixOf(spec);
            var values = new int[m.Length * m.Size];
            for (int i = 0; i < m.Length; i++)
                for (int j = 0; j < m.Size; j++)
                    values[i * m.Size + j] = m[i, j];
            Assert.That((m.Size, m.Length, m.IsPssm ? 1 : 0, m.Min, m.Max), Is.EqualTo((e["size"]!.GetValue<int>(), e["length"]!.GetValue<int>(), e["type"]!.GetValue<int>(), e["min"]!.GetValue<int>(), e["max"]!.GetValue<int>())), spec.ToJsonString());
            Assert.That(values, Is.EqualTo(Ints(e["values"]!)), spec.ToJsonString());
        }

        TestContext.Out.WriteLine($"{records.Count} matrices, {refused} refused");
        Assert.That(records, Has.Count.GreaterThan(100));
    }

    private static readonly Regex Timing = new(@"^( *(read and pack time|induced SA time|naive BWT time|clamp LCP time|ESA time|enumerate time|openmp prep time|profile init|profile creation|profile cleanup|alignment time|gcups): ).*$",
        RegexOptions.Multiline, TimeSpan.FromSeconds(10));

    [Test]
    public void Program_EqualsParasailAligner()
    {
        var records = Load("parasail_aligner_oracle.jsonl");
        var host = new ParasailAlignerHost(records[0]["memory"]!.GetValue<long>(), records[0]["processors"]!.GetValue<int>());
        var different = new List<string>();
        foreach (var record in records.Skip(1))
        {
            string[] args = record["args"]!.AsArray().Select(x => x!.GetValue<string>()).ToArray();
            var files = ((JsonObject)record["files"]!).ToDictionary(f => f.Key, f => Convert.FromBase64String(f.Value!.GetValue<string>()), StringComparer.Ordinal);
            byte[]? input = record["stdin"] is { } s ? Convert.FromBase64String(s.GetValue<string>()) : null;
            var r = ParasailAlignerProgram.Run(args, files, input, host);
            var e = (JsonObject)record["expected"]!;
            string command = string.Join(' ', args);
            if (r.ExitCode != e["exit"]!.GetValue<int>())
                different.Add($"{command}: exit {e["exit"]} vs {r.ExitCode}: {r.StdErr}");
            if (Timing.Replace(r.StdOut, "$1T") != e["stdout"]!.GetValue<string>())
                different.Add($"{command}: stdout");
            if (r.StdErr != e["stderr"]!.GetValue<string>())
                different.Add($"{command}: stderr, parasail {e["stderr"]}port {r.StdErr}");
            var expected = ((JsonObject)e["files"]!).ToDictionary(f => f.Key, f => f.Value!.GetValue<string>(), StringComparer.Ordinal);
            var actual = r.Files.ToDictionary(f => f.Key, f => Timing.Replace(f.Value, "$1T"), StringComparer.Ordinal);
            if (!expected.Keys.Order(StringComparer.Ordinal).SequenceEqual(actual.Keys.Order(StringComparer.Ordinal)) || expected.Any(f => actual[f.Key] != f.Value))
                different.Add($"{command}: files");
        }

        TestContext.Out.WriteLine($"{records.Count - 1} command lines");
        Assert.That(records, Has.Count.GreaterThan(600));
        Assert.That(different, Is.Empty, string.Join("\n", different.Take(10)));
    }

    [Test]
    public void Program_GzipInput_EqualsPlainInput()
    {
        byte[] fasta = Encoding.ASCII.GetBytes(">a\nACGTTGCAACGTAGCTAGCA\n>b\nACGTTGCAACGTAGCTAGCA\n");
        using var packed = new MemoryStream();
        using (var gzip = new System.IO.Compression.GZipStream(packed, System.IO.Compression.CompressionMode.Compress, leaveOpen: true))
            gzip.Write(fasta);
        var plain = ParasailAlignerProgram.Run(["-f", "d.fa", "-x"], new Dictionary<string, byte[]> { ["d.fa"] = fasta }, null);
        var zipped = ParasailAlignerProgram.Run(["-f", "d.fa", "-x"], new Dictionary<string, byte[]> { ["d.fa"] = packed.ToArray() }, null);
        Assert.That(plain.Files["parasail.csv"], Does.StartWith("0,1,20,20,"));
        Assert.That(zipped.Files["parasail.csv"], Is.EqualTo(plain.Files["parasail.csv"]));
    }

    [Test]
    public void FunctionNames_AndRefusals()
    {
        Assert.That(ParasailFunction.TryParse("parasail_sw_stats_rowcol_striped_profile_avx2_256_sat", out var f), Is.True);
        Assert.That((f!.Mode, f.Statistics, f.RowCol, f.Profile, f.Vectorization, f.Saturating, f.InstructionSet),
            Is.EqualTo((ParasailMode.Local, true, true, true, ParasailVectorization.Striped, true, (ParasailInstructionSet?)ParasailInstructionSet.Avx2)));
        foreach (string bad in new[] { "nw_stats_trace", "sg_flags_sat", "sw_diag", "sw_profile_striped_8", "nw_banded_trace", "sw_blocked_8", "xx" })
            Assert.That(ParasailFunction.TryParse(bad, out _), Is.False, bad);
        var m = ParasailMatrix.Builtin("blosum62");
        Assert.Throws<ArgumentException>(() => ParasailFunction.Parse("sg_flags").Run("ACGT", "ACGT", 10, 1, m));
        Assert.Throws<ArgumentException>(() => ParasailFunction.Parse("nw").Run("", "ACGT", 10, 1, m));
        Assert.Throws<ArgumentException>(() => ParasailFunction.Parse("nw").Run("ACGT", "ACGT", -1, 1, m));
        Assert.Throws<ArgumentException>(() => ParasailFunction.Parse("nw_banded").Run("ACGT", "ACGT", 10, 1, m));
    }
}
