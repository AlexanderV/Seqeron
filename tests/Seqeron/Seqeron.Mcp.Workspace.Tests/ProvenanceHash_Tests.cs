// MCP-WORKSPACE-001 - Provenance input hash: RFC 8785 (JCS) canonical JSON + SHA-256
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M27, M28, S7; INV-11)
// Source:   IETF RFC 8785 JSON Canonicalization Scheme, sections 3.2.2.2 (strings) and 3.2.3 (sorting by UTF-16 code units)
//           https://www.rfc-editor.org/rfc/rfc8785
//           W3C PROV-O https://www.w3.org/TR/prov-o/ (activity / entity mapping, DEC-5)
//           Oracle: tools/review/oracles/B34/workspace_oracle.py (canonical texts written by hand from RFC 8785, re-derived with Python json;
//                   digests by hashlib), TestData/Workspace/workspace_provenance_vectors.jsonl.gz

using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using NUnit.Framework;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class ProvenanceHash_Tests
{
    private const string Abc = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    private const string Empty = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";

    public static IEnumerable<string> VectorIds() => ReadRows(ProvenanceVectors).Select(r => r.GetProperty("id").GetString()!);

    private static (string Tool, string Version, List<FileHandle> Inputs, Dictionary<string, string> Parameters, string Canonical, string Sha256) Vector(string id)
    {
        JsonElement r = ReadRows(ProvenanceVectors).Single(x => x.GetProperty("id").GetString() == id);
        var inputs = r.GetProperty("inputs").EnumerateArray()
            .Select(i => new FileHandle(i.GetProperty("path").GetString()!, 3, i.GetProperty("sha256").GetString()!)).ToList();
        var parameters = r.GetProperty("parameters").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        return (r.GetProperty("tool").GetString()!, r.GetProperty("toolVersion").GetString()!, inputs, parameters,
            r.GetProperty("canonical").GetString()!, r.GetProperty("sha256").GetString()!);
    }

    private static string Sha256Of(string text) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(text))).ToLowerInvariant();

    #region ProvenanceHash.CanonicalJson / InputsHash - RFC 8785 vectors

    // M27 - prov_empty, prov_escape, prov_utf16_order: canonical text and digest equal the oracle
    [TestCaseSource(nameof(VectorIds))]
    public void CanonicalJson_AndInputsHash_EqualOracleVectors(string id)
    {
        var v = Vector(id);

        string canonical = ProvenanceHash.CanonicalJson(v.Tool, v.Version, v.Inputs, v.Parameters);
        string hash = ProvenanceHash.InputsHash(v.Tool, v.Version, v.Inputs, v.Parameters);

        Assert.Multiple(() =>
        {
            Assert.That(canonical, Is.EqualTo(v.Canonical), $"{id}: RFC 8785 canonical text (no whitespace, UTF-16 key order, escapes per 3.2.2.2)");
            Assert.That(hash, Is.EqualTo(v.Sha256), $"{id}: INV-11 inputsHash = SHA-256 of the canonical text (hashlib oracle)");
            Assert.That(hash, Does.Match("^[0-9a-f]{64}$"), "64 lower-case hex characters");
        });
    }

    [Test]
    public void OracleVectors_AreThree()
    {
        Assert.That(VectorIds().ToList(), Is.EqualTo(new[] { "prov_empty", "prov_escape", "prov_utf16_order" }),
            "TestSpec section 4: workspace_provenance_vectors has 3 rows");
    }

    // M27 (hand computation, RFC 8785 3.2.2.2) - control characters: \b \t \n \f \r short escapes, other C0 as lower-case \u00xx,
    // '"' and '\' escaped, DEL (U+007F), '/' and U+2028 emitted literally
    [Test]
    public void CanonicalJson_StringEscaping_FollowsRfc8785()
    {
        var parameters = new Dictionary<string, string> { ["p"] = "\b\t\n\f\r\u001f\"\\/\u007f\u2028" };

        string canonical = ProvenanceHash.CanonicalJson("t", "1", Array.Empty<FileHandle>(), parameters);

        Assert.That(canonical,
            Is.EqualTo("{\"inputs\":[],\"parameters\":{\"p\":\"\\b\\t\\n\\f\\r\\u001f\\\"\\\\/\u007f\u2028\"},\"tool\":\"t\",\"toolVersion\":\"1\"}"),
            "RFC 8785 3.2.2.2: only the listed escapes; everything else literal");
    }

    // M27 - the hash covers path + sha256 only: the size of an input handle is not part of the canonical text (DEC-5 shape)
    [Test]
    public void CanonicalJson_DoesNotContainInputSize()
    {
        var a = new[] { new FileHandle("reads/s1.fq", 3, Abc) };
        var b = new[] { new FileHandle("reads/s1.fq", 999, Abc) };
        var p = new Dictionary<string, string>();

        Assert.That(ProvenanceHash.CanonicalJson("t", "0", a, p), Is.EqualTo(ProvenanceHash.CanonicalJson("t", "0", b, p)),
            "DEC-5: canonical shape is {inputs:[{path,sha256}], parameters, tool, toolVersion}");
    }

    #endregion

    #region ProvenanceHash.InputsHash - sensitivity (INV-11)

    // M28 - changes with one input hash, one parameter value, the tool, the version, the input order, an input path
    [Test]
    public void InputsHash_ChangesWithEveryComponent()
    {
        var in1 = new FileHandle("reads/s1.fq", 3, Abc);
        var in2 = new FileHandle("reads/s2.fq", 0, Empty);
        var parameters = new Dictionary<string, string> { ["k"] = "21", ["mode"] = "exact" };
        string baseHash = ProvenanceHash.InputsHash("kmer_count", "1.0.0", new[] { in1, in2 }, parameters);

        string flippedByte = ProvenanceHash.InputsHash("kmer_count", "1.0.0",
            new[] { in1 with { Sha256 = Empty }, in2 }, parameters);
        string otherParam = ProvenanceHash.InputsHash("kmer_count", "1.0.0", new[] { in1, in2 },
            new Dictionary<string, string> { ["k"] = "22", ["mode"] = "exact" });
        string otherTool = ProvenanceHash.InputsHash("kmer_count2", "1.0.0", new[] { in1, in2 }, parameters);
        string otherVersion = ProvenanceHash.InputsHash("kmer_count", "1.0.1", new[] { in1, in2 }, parameters);
        string swapped = ProvenanceHash.InputsHash("kmer_count", "1.0.0", new[] { in2, in1 }, parameters);
        string otherPath = ProvenanceHash.InputsHash("kmer_count", "1.0.0", new[] { in1 with { Path = "reads/s9.fq" }, in2 }, parameters);

        Assert.Multiple(() =>
        {
            Assert.That(flippedByte, Is.Not.EqualTo(baseHash), "S14 item 2 / INV-11: depends on every input hash");
            Assert.That(otherParam, Is.Not.EqualTo(baseHash), "depends on every parameter value");
            Assert.That(otherTool, Is.Not.EqualTo(baseHash), "depends on the tool");
            Assert.That(otherVersion, Is.Not.EqualTo(baseHash), "depends on the tool version");
            Assert.That(swapped, Is.Not.EqualTo(baseHash), "INV-11: depends on input order");
            Assert.That(otherPath, Is.Not.EqualTo(baseHash), "depends on the input path");
        });
    }

    // M28 - parameter insertion order does not matter (RFC 8785: members sorted)
    [Test]
    public void InputsHash_IndependentOfParameterInsertionOrder()
    {
        var one = new Dictionary<string, string>(); one["a"] = "1"; one["b"] = "2"; one["c"] = "3";
        var two = new Dictionary<string, string>(); two["c"] = "3"; two["a"] = "1"; two["b"] = "2";
        var inputs = new[] { new FileHandle("x", 3, Abc) };

        Assert.Multiple(() =>
        {
            Assert.That(ProvenanceHash.InputsHash("t", "1", inputs, one), Is.EqualTo(ProvenanceHash.InputsHash("t", "1", inputs, two)),
                "RFC 8785 3.2.3: object members are sorted, so insertion order is irrelevant (INV-11)");
            Assert.That(ProvenanceHash.CanonicalJson("t", "1", inputs, one), Is.EqualTo(ProvenanceHash.CanonicalJson("t", "1", inputs, two)),
                "same canonical text");
        });
    }

    #endregion

    #region Lone surrogates (M39; defect D3)

    // M39 - RFC 8785 section 3.2.2.2: "invalid Unicode data like 'lone surrogates' ... MUST cause a compliant JCS
    // implementation to terminate with an appropriate error". Emitting the surrogate instead lets UTF-8 encoding
    // substitute U+FFFD, which collides with the record that really carries U+FFFD and breaks INV-11 ("depends on
    // ... every parameter value").
    // (the case is named rather than passed verbatim: a lone surrogate in a test name is not well-formed XML)
    [TestCase("loneHigh")]               // unpaired high surrogate
    [TestCase("loneLow")]                // unpaired low surrogate
    [TestCase("highThenLetter")]         // high surrogate followed by an ordinary character
    [TestCase("twoHighs")]               // two high surrogates
    [TestCase("letterThenLow")]          // low surrogate without a high one
    public void CanonicalJson_WithALoneSurrogateValue_Throws(string caseId)
    {
        string value = caseId switch
        {
            "loneHigh" => "\uD800",
            "loneLow" => "\uDFFF",
            "highThenLetter" => "a\uD800b",
            "twoHighs" => "\uD800\uD800",
            "letterThenLow" => "x\uDC00",
            _ => throw new ArgumentOutOfRangeException(nameof(caseId)),
        };
        var parameters = new Dictionary<string, string> { ["p"] = value };

        var ex = Assert.Throws<ArgumentException>(() => ProvenanceHash.CanonicalJson("t", "1", Array.Empty<FileHandle>(), parameters));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.Contain("surrogate"), "RFC 8785 3.2.2.2: terminate with an appropriate error");
            Assert.That(Assert.Throws<ArgumentException>(() => ProvenanceHash.InputsHash("t", "1", Array.Empty<FileHandle>(), parameters)),
                Is.Not.Null, "InputsHash terminates as well, so no colliding digest is ever produced");
        });
    }

    // M39 - the same for a parameter *name*, a tool name, a version and an input handle field
    [Test]
    public void CanonicalJson_WithALoneSurrogateElsewhere_Throws()
    {
        var inputs = new[] { new FileHandle("reads/\uD800.fq", 3, Abc) };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ProvenanceHash.CanonicalJson("t", "1", Array.Empty<FileHandle>(),
                new Dictionary<string, string> { ["\uD800"] = "1" }), "a parameter name with a lone surrogate");
            Assert.Throws<ArgumentException>(() => ProvenanceHash.CanonicalJson("t\uDC00", "1", Array.Empty<FileHandle>(),
                new Dictionary<string, string>()), "a tool name with a lone surrogate");
            Assert.Throws<ArgumentException>(() => ProvenanceHash.CanonicalJson("t", "1\uD800", Array.Empty<FileHandle>(),
                new Dictionary<string, string>()), "a tool version with a lone surrogate");
            Assert.Throws<ArgumentException>(() => ProvenanceHash.CanonicalJson("t", "1", inputs, new Dictionary<string, string>()),
                "an input path with a lone surrogate");
        });
    }

    // M39 - the digest of a lone surrogate must never equal the digest of its U+FFFD twin (the collision that was observed)
    [Test]
    public void InputsHash_NeverCollidesWithTheReplacementCharacter()
    {
        var replacement = new Dictionary<string, string> { ["p"] = "\uFFFD" };

        Assert.Multiple(() =>
        {
            Assert.That(ProvenanceHash.InputsHash("t", "1", Array.Empty<FileHandle>(), replacement), Does.Match("^[0-9a-f]{64}$"),
                "U+FFFD itself is a perfectly valid character and is hashed normally");
            Assert.Throws<ArgumentException>(() => ProvenanceHash.InputsHash("t", "1", Array.Empty<FileHandle>(),
                new Dictionary<string, string> { ["p"] = "\uD800" }), "its lone-surrogate twin has no digest at all, so the two cannot collide");
        });
    }

    // M39 - a valid surrogate *pair* is still emitted literally (RFC 8785 3.2.2.2 "as is"), unchanged by the new check
    [Test]
    public void CanonicalJson_WithAValidSurrogatePair_IsUnchanged()
    {
        var parameters = new Dictionary<string, string> { ["p"] = "\U0001F600" };

        Assert.That(ProvenanceHash.CanonicalJson("t", "1", Array.Empty<FileHandle>(), parameters),
            Is.EqualTo("{\"inputs\":[],\"parameters\":{\"p\":\"\U0001F600\"},\"tool\":\"t\",\"toolVersion\":\"1\"}"),
            "RFC 8785 3.2.2.2: a paired surrogate is valid Unicode and is emitted as is");
    }

    #endregion

    #region UTF-16 ordering (S7)

    // S7 - keys sorted by UTF-16 code units, incl. surrogate pairs: "a" (0061) < U+1F600 (D83D DE00) < U+1F601 (D83D DE01) < U+FF5E (FF5E)
    [Test]
    public void CanonicalJson_SortsKeysByUtf16CodeUnits_IncludingSurrogatePairs()
    {
        var parameters = new Dictionary<string, string>
        {
            ["\uFF5E"] = "4", ["\U0001F601"] = "3", ["a"] = "1", ["\U0001F600"] = "2",
        };

        string canonical = ProvenanceHash.CanonicalJson("t", "1", Array.Empty<FileHandle>(), parameters);

        Assert.That(canonical,
            Is.EqualTo("{\"inputs\":[],\"parameters\":{\"a\":\"1\",\"\U0001F600\":\"2\",\"\U0001F601\":\"3\",\"\uFF5E\":\"4\"},\"tool\":\"t\",\"toolVersion\":\"1\"}"),
            "RFC 8785 3.2.3: sort by UTF-16 code units (not code points, not UTF-8 bytes); hand computed");
        Assert.That(ProvenanceHash.InputsHash("t", "1", Array.Empty<FileHandle>(), parameters), Is.EqualTo(Sha256Of(canonical)),
            "hash of the canonical text (System.Security.Cryptography SHA-256)");
    }

    #endregion
}
