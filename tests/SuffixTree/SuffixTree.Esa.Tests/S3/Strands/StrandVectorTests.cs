using System.Text.Json;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1: the product against the golden vectors of S3.1 (<c>complement.jsonl</c>, <c>strand.jsonl</c>, <c>strand_matches.jsonl</c>, read in place from <c>analysis/s3/s31/vectors</c>): the files that a second implementer
/// re-computes from DEFINITIONS.md alone (S3.1 checked them with a Python program written from the text), so that the product is compared with something that is not the C# oracle either.
/// </summary>
[TestFixture]
public class StrandVectorTests
{
    private static string Dir => Path.Combine(MummerCorpus.RepositoryRoot, "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s31", "vectors");

    private static List<JsonElement> Records(string file)
    {
        var records = new List<JsonElement>();
        foreach (string line in File.ReadLines(Path.Combine(Dir, file)))
        {
            if (line.Length == 0) continue;
            using JsonDocument document = JsonDocument.Parse(line);
            records.Add(document.RootElement.Clone());
        }

        return records;
    }

    private static StrandAlphabet Alphabet(JsonElement r) => r.GetProperty("alphabet").GetString() == "rna" ? StrandAlphabet.Rna : StrandAlphabet.Dna;

    private static long[] Longs(JsonElement array) => [.. array.EnumerateArray().Select(e => e.GetInt64())];

    [Test]
    public void TheComplementVectors_EqualTheProduct()
    {
        int tables = 0, strings = 0;
        foreach (JsonElement r in Records("complement.jsonl"))
        {
            StrandAlphabet alphabet = r.TryGetProperty("alphabet", out _) ? Alphabet(r) : StrandAlphabet.Dna;
            string id = r.GetProperty("id").GetString()!;
            if (r.TryGetProperty("complement", out JsonElement table))
            {
                Dictionary<char, char> expected = table.EnumerateObject().ToDictionary(p => p.Name[0], p => p.Value.GetString()![0]);
                for (int u = 0; u <= char.MaxValue; u++)
                {
                    bool has = alphabet.TryComplement((char)u, out char got);
                    Assert.That(has, Is.EqualTo(expected.ContainsKey((char)u)), $"{id} U+{u:X4}");
                    if (has) Assert.That(got, Is.EqualTo(expected[(char)u]), $"{id} U+{u:X4}");
                }

                tables++;
            }
            else if (r.TryGetProperty("string", out JsonElement s))
            {
                string text = s.GetString()!;
                if (r.TryGetProperty("rc", out JsonElement rc)) Assert.That(alphabet.ReverseComplement(text), Is.EqualTo(rc.GetString()), id);
                else
                {
                    var ex = Assert.Throws<ArgumentException>(() => alphabet.ReverseComplement(text), id);
                    Assert.That(StrandSupport.NamesTheLetter(ex!.Message, text, r.GetProperty("index").GetInt32()), Is.True, $"{id}: {ex.Message}");
                }

                strings++;
            }
        }

        TestContext.Out.WriteLine($"S32-REPORT definition=vectors-complement stage=default tables={tables} strings={strings} differences=0");
        Assert.That(tables, Is.EqualTo(2));
        Assert.That(strings, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void TheStrandVectors_EqualTheProduct_InMemoryAndOverAContainer()
    {
        int cases = 0, refused = 0, containers = 0;
        foreach (JsonElement r in Records("strand.jsonl"))
        {
            if (!r.TryGetProperty("pattern", out JsonElement p)) continue;
            string text = r.GetProperty("text").GetString()!, pattern = p.GetString()!;
            StrandAlphabet alphabet = Alphabet(r);
            string id = r.GetProperty("id").GetString()!;
            using EsaSuffixTree memory = StrandSupport.Memory(text);
            using EsaSuffixTree? file = StrandSupport.Container(text);
            if (file is not null) containers++;
            EsaSuffixTree[] trees = file is null ? [memory] : [memory, file];
            foreach (EsaSuffixTree tree in trees)
            {
                CheckStrandVector(tree, r, id, text, pattern, alphabet);
            }

            cases++;
            if (r.TryGetProperty("error", out _)) refused++;
        }

        TestContext.Out.WriteLine($"S32-REPORT definition=vectors-strand stage=default cases={cases} refused={refused} overAContainer={containers} differences=0");
        Assert.That(cases, Is.GreaterThanOrEqualTo(100));
    }

    private static void CheckStrandVector(EsaSuffixTree tree, JsonElement r, string id, string text, string pattern, StrandAlphabet alphabet)
    {
        long[] forward = Longs(r.GetProperty("forward"));
        var hits = new StrandHit[text.Length + 2];
        int n = tree.Locate(pattern, StrandMode.Forward, alphabet, 0, hits);
        Assert.That(hits.Take(n).Select(h => h.TextStart).Order(), Is.EqualTo(forward), $"{id} forward");
        Assert.That(hits.Take(n).All(h => h.Strand == Strand.Forward && h.StrandStart == h.TextStart && h.Length == pattern.Length), Is.True, $"{id} forward fields");
        if (r.TryGetProperty("error", out JsonElement error))
        {
            Assert.That(error.GetString(), Is.EqualTo("no_complement"));
            foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
            {
                var ex = Assert.Throws<ArgumentException>(() => tree.LongCount(pattern, mode, alphabet), $"{id} {mode}");
                Assert.That(StrandSupport.NamesTheLetter(ex!.Message, pattern, r.GetProperty("index").GetInt32()), Is.True, $"{id} {mode}: {ex.Message}");
            }

            return;
        }

        long[] reverse = Longs(r.GetProperty("reverse")), strandStarts = Longs(r.GetProperty("reverse_strand"));
        n = tree.Locate(pattern, StrandMode.Reverse, alphabet, 0, hits);
        Assert.That(hits.Take(n).OrderBy(h => h.TextStart).Select(h => (h.TextStart, h.StrandStart)), Is.EqualTo(reverse.Zip(strandStarts)), $"{id} reverse");
        Assert.That(hits.Take(n).All(h => h.Strand == Strand.Reverse && h.Length == pattern.Length), Is.True, $"{id} reverse fields");
        JsonElement count = r.GetProperty("count");
        Assert.That(tree.LongCount(pattern, StrandMode.Forward, alphabet), Is.EqualTo(count.GetProperty("forward").GetInt64()), id);
        Assert.That(tree.LongCount(pattern, StrandMode.Reverse, alphabet), Is.EqualTo(count.GetProperty("reverse").GetInt64()), id);
        Assert.That(tree.LongCount(pattern, StrandMode.Both, alphabet), Is.EqualTo(count.GetProperty("both").GetInt64()), id);
        Assert.That(tree.Exists(pattern, StrandMode.Both, alphabet), Is.EqualTo(count.GetProperty("both").GetInt64() > 0), id);
        Assert.That(r.GetProperty("palindrome").GetBoolean(), Is.EqualTo(string.Equals(alphabet.ReverseComplement(pattern), pattern, StringComparison.Ordinal)), id + ": the empty pattern is its own reverse complement");
    }

    [Test]
    public void TheStrandMatchVectors_EqualTheProduct()
    {
        int cases = 0, refused = 0;
        foreach (JsonElement r in Records("strand_matches.jsonl"))
        {
            if (!r.TryGetProperty("query", out JsonElement q)) continue;
            string text = r.GetProperty("text").GetString()!, query = q.GetString()!, id = r.GetProperty("id").GetString()!;
            int min = r.GetProperty("min").GetInt32();
            StrandAlphabet alphabet = Alphabet(r);
            using EsaSuffixTree tree = StrandSupport.Memory(text);
            if (r.TryGetProperty("error", out _))
            {
                var ex = Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatches(query, min, StrandMode.Both, alphabet), id);
                Assert.That(StrandSupport.NamesTheLetter(ex!.Message, query, r.GetProperty("index").GetInt32()), Is.True, $"{id}: {ex.Message}");
                refused++;
            }
            else
            {
                CheckMatchVector(r.GetProperty("mem"), tree.FindMaximalExactMatches(query, min, StrandMode.Both, alphabet), id + " mem");
                CheckMatchVector(r.GetProperty("mum_both"), tree.FindMaximalUniqueMatches(query, min, StrandMode.Both, alphabet, MumUniqueness.Both), id + " mum_both");
                CheckMatchVector(r.GetProperty("mum_reference"), tree.FindMaximalUniqueMatches(query, min, StrandMode.Both, alphabet, MumUniqueness.Reference), id + " mum_reference");
            }

            cases++;
        }

        TestContext.Out.WriteLine($"S32-REPORT definition=vectors-strand-matches stage=default cases={cases} refused={refused} differences=0");
        Assert.That(cases, Is.GreaterThanOrEqualTo(100));
    }

    private static void CheckMatchVector(JsonElement expected, IReadOnlyList<ProductMatch> got, string what)
    {
        long[][] forward = [.. expected.GetProperty("forward").EnumerateArray().Select(Longs)], reverse = [.. expected.GetProperty("reverse").EnumerateArray().Select(Longs)];
        Assert.That(got.Where(m => m.Strand == Strand.Forward).Select(m => new[] { m.TextStart, m.QueryStart, m.Length }), Is.EqualTo(forward), what + " forward");
        Assert.That(got.Where(m => m.Strand == Strand.Reverse).Select(m => new[] { m.TextStart, m.QueryStart, m.Length, m.ForwardQueryStart }), Is.EqualTo(reverse), what + " reverse");
        Assert.That(got.Select(m => m.Strand), Is.Ordered, what + ": the forward matches come before the reverse matches");
    }
}
