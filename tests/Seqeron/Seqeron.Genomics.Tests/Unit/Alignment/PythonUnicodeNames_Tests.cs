// B10 p12: \N{name} of the Python regular expressions (cutadapt --length-tag) against CPython 3.12.3 (unicodedata 15.0.0).
// Oracle: tools/review/oracles/B10/python_unicode_names_oracle.py (python_unicode_names_oracle.jsonl: digests of every name lookup() knows, probes, re.compile rows).

using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class PythonUnicodeNames_Tests
{
    private static List<JsonElement> Rows(string property) =>
        OracleData.ReadRows("python_unicode_names_oracle.jsonl").Where(r => r.TryGetProperty(property, out _)).ToList();

    private static string Digest(IEnumerable<string> lines) => Convert.ToHexStringLower(SHA256.HashData(
        Encoding.ASCII.GetBytes(string.Join('\n', lines.Order(StringComparer.Ordinal)) + "\n")));

    [Test]
    public void ListedNames_AreExactlyThoseOfCPython()
    {
        var row = Rows("digest").Single();
        var listed = PythonUnicodeNames.Listed;
        Assert.That(listed, Has.Count.EqualTo(row.GetProperty("count").GetInt32()));
        Assert.That(Digest(listed.Select(p => $"{p.Key};{p.Value:X}")), Is.EqualTo(row.GetProperty("digest").GetString()));
    }

    [Test]
    public void AlgorithmicNames_AreExactlyThoseOfCPython()
    {
        string[] l = "G,GG,N,D,DD,R,M,B,BB,S,SS,,J,JJ,C,K,T,P,H".Split(',');
        string[] v = "A,AE,YA,YAE,EO,E,YEO,YE,O,WA,WAE,OE,YO,U,WEO,WE,WI,YU,EU,YI,I".Split(',');
        string[] t = ",G,GG,GS,N,NJ,NH,D,L,LG,LM,LB,LS,LT,LP,LH,M,B,BS,S,SS,NG,J,C,K,T,P,H".Split(',');
        var found = new List<string>();
        int code = 0xAC00;
        foreach (string a in l)
            foreach (string b in v)
                foreach (string c in t)
                {
                    string name = "HANGUL SYLLABLE " + a + b + c;
                    Assert.That(PythonUnicodeNames.Lookup(name), Is.EqualTo(code), name);
                    found.Add($"{name};{code++:X}");
                }

        for (int cp = 0; cp < 0x110000; cp++)
        {
            string name = $"CJK UNIFIED IDEOGRAPH-{cp:X4}";
            int got = PythonUnicodeNames.Lookup(name);
            if (got >= 0) found.Add($"{name};{got:X}");
        }

        var row = Rows("algorithmic").Single();
        Assert.That(found, Has.Count.EqualTo(row.GetProperty("count").GetInt32()));
        Assert.That(Digest(found), Is.EqualTo(row.GetProperty("algorithmic").GetString()));
    }

    [Test]
    public void Lookup_ProbesEqualCPython()
    {
        var rows = Rows("lookup");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(450));
        var differences = rows.Select(r => (Name: r.GetProperty("lookup").GetString()!, Code: r.GetProperty("code").GetInt32()))
            .Where(r => PythonUnicodeNames.Lookup(r.Name) != r.Code).Select(r => $"'{r.Name}': {PythonUnicodeNames.Lookup(r.Name)} != {r.Code}").ToList();
        Assert.That(differences, Is.Empty, string.Join("\n", differences.Take(15)));
    }

    [Test]
    public void Translate_NamedEscapes_EqualCPythonRe()
    {
        var rows = Rows("pattern");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(25));
        const string alphabet = "019aAbB{}N -#";
        var texts = alphabet.SelectMany(a => new[] { a.ToString() }.Concat(alphabet.Select(b => $"{a}{b}"))).ToList();
        foreach (var row in rows)
        {
            string pattern = row.GetProperty("pattern").GetString()!;
            if (!row.GetProperty("ok").GetBoolean())
            {
                Assert.Throws<ArgumentException>(() => PythonRegexTranslator.Translate(pattern), pattern);
                continue;
            }

            var regex = new Regex(PythonRegexTranslator.Translate(pattern).Pattern, RegexOptions.CultureInvariant);
            Assert.That(texts.Where(x => regex.IsMatch(x)), Is.EqualTo(row.GetProperty("matches").EnumerateArray().Select(m => m.GetString())), pattern);
        }
    }
}
