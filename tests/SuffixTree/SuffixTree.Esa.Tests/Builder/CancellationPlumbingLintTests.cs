using System.Text.RegularExpressions;
using SuffixTree.Esa.Tests.Views;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// The token must reach every stage that loops over the data (work package S2.12): the defect that the measurement of the latency found in PH4 was a stage that built its own options and did not pass the token on, and a call that forgets it is not seen by any behaviour that a test can
/// produce without a clock (the next look at the token is a few statements further on). So the construction of the options of every stage that has a <c>Cancellation</c> property, and every call of the two passes that take a token as an argument, are read as text, in the way of
/// <see cref="SpanLintTests"/>: a site that does not pass the token must be on the list with its reason.
/// </summary>
[TestFixture]
public sealed class CancellationPlumbingLintTests
{
    private static readonly string[] s_optionTypes = ["PackedTextWriterOptions", "SaBuildOptions", "ExtDcsOptions", "SortOptions", "DistOptions", "ExtLcpOptions", "LcpChildOptions", "BwtOptions", "PsiOptions"];

    /// <summary>The sites that make options without the token, with the reason.</summary>
    private static readonly (string File, string Type, string Reason)[] s_withoutToken =
    [
        ("External/LcpChildBuilder.cs", "ExtLcpOptions", "Resolve: the reference geometry, made only to ask how many bytes a worker takes at the reference size; nothing runs with it"),
    ];

    private static string EsaDirectory => Path.Combine(SpanLint.RepositoryRoot(), "src", "SuffixTree", "Algorithms", "SuffixTree.Esa");

    private static IEnumerable<(string File, string Text)> Sources()
        => Directory.EnumerateFiles(Path.Combine(EsaDirectory, "External"), "*.cs", SearchOption.AllDirectories).Select(f => (Path.GetRelativePath(EsaDirectory, f).Replace('\\', '/'), File.ReadAllText(f)));

    /// <summary>The text between the brace that follows <paramref name="from"/> and its closing brace.</summary>
    private static string Block(string text, int from)
    {
        int depth = 1, i = from;
        while (depth > 0 && i < text.Length)
        {
            if (text[i] == '{') depth++;
            else if (text[i] == '}') depth--;
            i++;
        }
        return text[from..(i - 1)];
    }

    [Test]
    public void EverySiteThatMakesTheOptionsOfAStage_PassesTheToken_OrIsOnTheListWithItsReason()
    {
        var missing = new List<string>();
        int seen = 0;
        foreach ((string file, string text) in Sources())
        {
            foreach (string type in s_optionTypes)
            {
                foreach (Match m in Regex.Matches(text, @"new\s+" + type + @"\s*(\([^)]*\))?\s*\{"))
                {
                    seen++;
                    string body = Block(text, m.Index + m.Length);
                    if (!body.Contains("Cancellation", StringComparison.Ordinal) && !s_withoutToken.Any(a => a.File == file && a.Type == type)) missing.Add($"{file}: new {type} at offset {m.Index}");
                }
            }
        }
        Assert.That(seen, Is.GreaterThanOrEqualTo(10), "the scan finds the sites (the builder makes ten of them and the resolver one more)");
        Assert.That(missing, Is.Empty, "a stage whose options are made here without the token does not stop at a request");
        foreach ((string file, string type, _) in s_withoutToken) Assert.That(Sources().Any(s => s.File == file && Regex.IsMatch(s.Text, @"new\s+" + type + @"\s*\{")), Is.True, $"the entry {file} / {type} of the list still names a site");
    }

    [Test]
    public void EveryCallOfTheChecksumPass_AndOfTheRmqWriter_PassesTheToken()
    {
        var missing = new List<string>();
        int calls = 0;
        foreach ((string file, string text) in Sources())
        {
            foreach (string call in new[] { "SesaChecksums.Compute(", "RmqWriter.Build(" })
            {
                int at = 0;
                while ((at = text.IndexOf(call, at, StringComparison.Ordinal)) >= 0)
                {
                    int open = at + call.Length, depth = 1, i = open;
                    while (depth > 0 && i < text.Length)
                    {
                        if (text[i] == '(') depth++;
                        else if (text[i] == ')') depth--;
                        i++;
                    }
                    calls++;
                    if (!text[open..(i - 1)].Contains("cancellation:", StringComparison.Ordinal)) missing.Add($"{file}: {call} at offset {at}");
                    at = i;
                }
            }
        }
        Assert.That(calls, Is.GreaterThanOrEqualTo(6), "the builder calls the two passes twice and the resume of the build four times");
        Assert.That(missing, Is.Empty, "a pass over the container that is called without the token does not stop at a request");
    }

    [Test]
    public void TheScanner_FindsASiteThatLeavesTheTokenOut()
    {
        string source = "var a = new SortOptions { Threads = 2, Cancellation = token }; var b = new SortOptions { Threads = 2 };";
        int found = 0, without = 0;
        foreach (Match m in Regex.Matches(source, @"new\s+SortOptions\s*(\([^)]*\))?\s*\{"))
        {
            found++;
            if (!Block(source, m.Index + m.Length).Contains("Cancellation", StringComparison.Ordinal)) without++;
        }
        Assert.That((found, without), Is.EqualTo((2, 1)));
    }
}
