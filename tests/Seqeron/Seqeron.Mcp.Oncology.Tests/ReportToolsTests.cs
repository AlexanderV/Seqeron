// MCP-GAP-001 - the generic report renderer as MCP tools (gap item 76): report_build,
// report_sequence_analysis, report_comparison.
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md (S5, S13, S14; dataset "report rendering";
//   corner cases 22-26; DEC-5, DEC-5b, DEC-6; open questions Q-2, Q-6)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M39-M46, S9-S11; INV-20, INV-21, INV-22, INV-23
// Source: RFC 4180, Common Format and MIME Type for Comma-Separated Values (CSV) Files -
//   https://www.rfc-editor.org/rfc/rfc4180
//   Rule 6: "Fields containing line breaks (CRLF), double quotes, and commas should be enclosed in
//   double-quotes."  Rule 7: "If double-quotes are used to enclose fields, then a double-quote appearing
//   inside a field must be escaped by preceding it with another double quote. For example:
//   \"aaa\",\"b\"\"bb\",\"ccc\"".
// Source: RFC 8259, The JavaScript Object Notation (JSON) Data Interchange Format -
//   https://www.rfc-editor.org/rfc/rfc8259
// Source: Model Context Protocol specification 2026-07-28, "Tools" -
//   https://modelcontextprotocol.io/specification/2026-07-28/server/tools
//
// The report tools are stateless by design (Evidence DEC-5): ReportBuilder is a mutable fluent object and
// Build() stamps DateTime.UtcNow, so the whole report is taken in one call and the stamped instant is
// returned to the caller instead of being hidden inside the body. There is deliberately NO report_save
// tool (DEC-5b / Q-6): ReportGenerator.SaveToFile writes to any path the caller names, so the rendered
// text is returned and written with workspace_write_text, which enforces the workspace root.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Globalization;
using System.Reflection;
using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// Binding tests of the three report tools: the RFC 4180 CSV quoting of the rendered tables, the
/// well-formed JSON rendering with a round-trip <c>generatedAt</c>, determinism apart from the clock,
/// every declared output format, the seven section types, and the absence of any write path.
/// </summary>
[TestFixture]
public sealed class ReportToolsTests
{
    private static ReportSectionInputDto TableSection(
        string title, IReadOnlyList<string> headers, params string[][] rows) =>
        new(title, "Table", Table: new TableDataDto(headers, rows.Select(r => (IReadOnlyList<string>)r).ToList()));

    #region report_build

    // M39 / INV-20 - RFC 4180 rules 6 and 7 on the rendered CSV: a cell with a comma or a double quote is
    // enclosed in double quotes and an inner quote is doubled; any other cell is emitted bare (rule 5:
    // "Each field may or may not be enclosed in double quotes").
    [Test]
    public void M39_CsvRenderingFollowsRfc4180QuotingRules()
    {
        var result = OncologyTools.ReportBuild(
            "Quoting", sections: new[] { TableSection("Cells", new[] { "value" }, ["a,b"], ["say \"hi\""], ["abc"]) },
            format: "Csv");

        Assert.Multiple(() =>
        {
            Assert.That(result.Content, Does.Contain("\"a,b\""),
                "RFC 4180 rule 6: a field containing a comma is enclosed in double quotes");
            Assert.That(result.Content, Does.Contain("\"say \"\"hi\"\"\""),
                "RFC 4180 rule 7: an inner double quote is escaped by preceding it with another double quote");
            Assert.That(Regex.IsMatch(result.Content, @"(?m)^abc$"), Is.True,
                "RFC 4180 rule 5: a field with no comma, quote or line break is emitted bare");
        });
    }

    // S9 - the corner cases of the quoting rule (Evidence corner cases 22, 23): a LONE CR is not a CRLF
    // line break, so a field carrying one stays bare within the letter of rule 6; an empty field is the
    // empty string, not a pair of quotes; a field with both a comma and a quote is quoted and doubled.
    [Test]
    public void S9_CsvCornerCases_LoneCarriageReturnEmptyFieldAndBoth()
    {
        var result = OncologyTools.ReportBuild(
            "Corners", sections: new[] { TableSection("Cells", new[] { "value" }, ["a\rb"], [""], ["x,\"y"]) },
            format: "Csv");

        Assert.Multiple(() =>
        {
            Assert.That(result.Content, Does.Contain("a\rb").And.Not.Contain("\"a\rb\""),
                "RFC 4180 rule 6 names the CRLF line break; a lone CR is not one, so the field stays bare " +
                "(Evidence corner case 22 - recorded, not a defect of the binding)");
            Assert.That(result.Content, Does.Not.Contain("\"\"\n").And.Not.Contain("\"\"\r\n"),
                "an empty field is the empty string, not a quoted empty string (Evidence corner case 23)");
            Assert.That(result.Content, Does.Contain("\"x,\"\"y\""),
                "RFC 4180 rules 6 and 7 together: quoted because of the comma, inner quote doubled");
        });
    }

    // M40 / INV-21 - the JSON rendering parses as a JSON object and its generatedAt member is the very
    // instant the tool reports, written with the round-trip format specifier "o" (RFC 8259; the invariant
    // culture is read in ReportGenerator.GenerateJson).
    [Test]
    public void M40_JsonRenderingIsWellFormedAndTheTimestampRoundTrips()
    {
        var result = OncologyTools.ReportBuild("JSON report", "A description", format: "Json");

        using var document = JsonDocument.Parse(result.Content);

        Assert.Multiple(() =>
        {
            Assert.That(document.RootElement.ValueKind, Is.EqualTo(JsonValueKind.Object),
                "RFC 8259: the rendered text is a JSON object");
            Assert.That(document.RootElement.GetProperty("title").GetString(), Is.EqualTo("JSON report"));
            string generatedAt = document.RootElement.GetProperty("generatedAt").GetString()!;
            Assert.That(
                DateTime.TryParse(generatedAt, CultureInfo.InvariantCulture, DateTimeStyles.RoundtripKind, out _),
                Is.True, "generatedAt is an ISO-8601 instant (round-trip specifier \"o\")");
            Assert.That(generatedAt, Is.EqualTo(result.GeneratedAt),
                "INV-21: the instant the tool reports is the instant it stamped into the document - the only " +
                "non-deterministic field is surfaced, not buried (Evidence DEC-5, pitfall 7)");
        });
    }

    // M41 / INV-22 - two calls with identical arguments are byte-identical once generatedAt is masked:
    // Build() stamps DateTime.UtcNow and nothing else varies.
    [Test]
    public void M41_TwoCallsAreIdenticalApartFromTheClock()
    {
        var sections = new[] { TableSection("Cells", new[] { "value" }, ["abc"]) };

        var first = OncologyTools.ReportBuild("Deterministic", "desc", sections: sections, format: "Json");
        var second = OncologyTools.ReportBuild("Deterministic", "desc", sections: sections, format: "Json");

        Assert.Multiple(() =>
        {
            Assert.That(second.Content.Replace(second.GeneratedAt, "<generatedAt>", StringComparison.Ordinal),
                Is.EqualTo(first.Content.Replace(first.GeneratedAt, "<generatedAt>", StringComparison.Ordinal)),
                "INV-22: with the stamped instant masked the two documents are byte-identical");
            Assert.That(second.SectionCount, Is.EqualTo(first.SectionCount), "INV-22: the section count is stable");
            Assert.That(second.Format, Is.EqualTo(first.Format), "INV-22: the echoed format is stable");
        });
    }

    // M42 - every declared OutputFormat renders, the name is accepted case-insensitively, and the result
    // echoes the canonical enum name (ReportGenerator.Generate switches over the five members).
    [TestCase("html", "Html")]
    [TestCase("JSON", "Json")]
    [TestCase("markdown", "Markdown")]
    [TestCase("PlainText", "PlainText")]
    [TestCase("csv", "Csv")]
    public void M42_EveryDeclaredFormatRenders(string requested, string canonical)
    {
        var result = OncologyTools.ReportBuild(
            "Formats", sections: new[] { TableSection("Cells", new[] { "value" }, ["abc"]) }, format: requested);

        Assert.Multiple(() =>
        {
            Assert.That(result.Content, Is.Not.Empty, $"{canonical} renders a non-empty document");
            Assert.That(result.Format, Is.EqualTo(canonical),
                "the result echoes the canonical OutputFormat name, whatever case the caller used");
        });
    }

    // M43 / INV-4 - an unknown format is refused BEFORE anything is built, with the accepted values named
    // so that the model can self-correct (MCP: a tool execution error carries actionable feedback).
    [Test]
    public void M43_UnknownFormatIsRefusedBeforeBuilding()
    {
        var thrown = Assert.Throws<ArgumentException>(() => OncologyTools.ReportBuild("Nope", format: "Pdf"))!;

        Assert.Multiple(() =>
        {
            foreach (string name in new[] { "Html", "Json", "Markdown", "PlainText", "Csv" })
            {
                Assert.That(thrown.Message, Does.Contain(name), $"the message names the accepted value {name}");
            }
        });
    }

    // M44 - each of the seven ReportSectionType members reaches its own builder method, the sections keep
    // the caller's order, and the Markdown rendering carries every section title.
    [Test]
    public void M44_EverySectionTypeReachesItsBuilderMethod()
    {
        var sections = new ReportSectionInputDto[]
        {
            new("A summary", "Summary", Content: "summary text"),
            TableSection("A table", new[] { "h" }, ["cell"]),
            new("Some statistics", "Statistics",
                Statistics: new Dictionary<string, double> { ["metric"] = 1.5 }),
            new("A sequence", "Sequence", Sequence: "ACGTACGTAC"),
            new("An alignment", "Alignment",
                Alignment: new[] { new NamedSequenceDto("s1", "ACGT"), new NamedSequenceDto("s2", "ACGA") }),
            new("A chart", "Chart",
                Chart: new ChartConfigDto("bar", "A chart", new[] { "x" }, new[] { 2.0 })),
            new("Something custom", "Custom", Content: "custom text"),
        };

        var result = OncologyTools.ReportBuild("Seven", sections: sections, format: "Markdown");

        Assert.Multiple(() =>
        {
            Assert.That(result.SectionCount, Is.EqualTo(7), "the seven declared section types, in input order");
            foreach (var section in sections)
            {
                Assert.That(result.Content, Does.Contain(section.Title),
                    $"the Markdown rendering carries the title of the '{section.Type}' section");
            }

            Assert.That(result.Content, Does.Contain("summary text"), "the Summary content is rendered");
            Assert.That(result.Content, Does.Contain("ACGTACGTAC"), "the Sequence content is rendered");
            Assert.That(result.Content, Does.Contain("metric"), "the Statistics keys are rendered");
        });
    }

    // M44 (second half) - an unknown section type is refused with the seven names listed, so the
    // object-typed Data dictionary is never constructed by the caller (Evidence corner case 26).
    [Test]
    public void M44_UnknownSectionTypeIsRefused()
    {
        var thrown = Assert.Throws<ArgumentException>(() => OncologyTools.ReportBuild(
            "Bad section", sections: new ReportSectionInputDto[] { new("x", "Histogram") }))!;

        Assert.That(thrown.Message, Does.Contain("Summary").And.Contain("Custom"),
            "the message lists the declared ReportSectionType names");
    }

    // M45 / INV-23 - no report tool writes to the file system: ReportGenerator.SaveToFile is not reachable
    // from any tool, no tool exposes a path parameter, and running every report tool with the process
    // working directory pointed at an empty directory leaves it empty (Evidence DEC-5b, Q-6).
    [Test]
    [NonParallelizable]
    public void M45_NoReportToolWritesToTheFileSystem()
    {
        string sandbox = Path.Combine(TestContext.CurrentContext.TestDirectory, "mcp-gap-001-report-sandbox");
        Directory.CreateDirectory(sandbox);
        string previous = Directory.GetCurrentDirectory();
        try
        {
            Directory.SetCurrentDirectory(sandbox);

            OncologyTools.ReportBuild("No writes", sections: new[] { TableSection("t", new[] { "h" }, ["c"]) });
            OncologyTools.ReportSequenceAnalysis("seq", "ACGT", 0.25, 0.25, 0.25, 0.25, 0.5);
            OncologyTools.ReportComparison("cmp", new[] { new NamedSequenceDto("a", "ACGT") });

            Assert.That(Directory.GetFileSystemEntries(sandbox), Is.Empty,
                "INV-23: the report tools return the rendered text; writing it is workspace_write_text's job, " +
                "which enforces the workspace root (Evidence DEC-5b)");
        }
        finally
        {
            Directory.SetCurrentDirectory(previous);
            Directory.Delete(sandbox, recursive: true);
        }

        Assert.Multiple(() =>
        {
            foreach (string toolName in new[] { "report_build", "report_sequence_analysis", "report_comparison" })
            {
                var names = ToolMethod(toolName).GetParameters().Select(p => p.Name!).ToList();
                Assert.That(names, Has.None.Contains("path").IgnoreCase,
                    $"{toolName} exposes no path parameter (INV-23)");
                Assert.That(names, Has.None.Contains("file").IgnoreCase,
                    $"{toolName} exposes no file parameter (INV-23)");
            }

            Assert.That(typeof(OncologyTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
                .Any(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name
                    is "report_save"), Is.False,
                "Q-6 was decided NO: SaveToFile writes wherever the model asks, outside any containment");
        });
    }

    // S11 - a report with a title and no sections is a valid report: no section, and every format still
    // renders a non-empty document.
    [Test]
    public void S11_EmptyReportRendersInEveryFormat()
    {
        Assert.Multiple(() =>
        {
            foreach (string format in new[] { "Html", "Json", "Markdown", "PlainText", "Csv" })
            {
                var result = OncologyTools.ReportBuild("Empty", format: format);
                Assert.That(result.SectionCount, Is.Zero, "no sections were given");
                Assert.That(result.Content, Is.Not.Empty, $"{format} still renders the header");
            }
        });
    }

    // S10 - the HTML rendering is a lossless round trip and nothing the caller supplies becomes markup:
    // the title, the description and a table cell each carrying a script tag and the characters & " ' come
    // back EXACTLY as given once the five output-encoded characters are decoded, and the document contains
    // no script element. Stated as a round-trip property, not as a snapshot of the escape table.
    [Test]
    public void S10_HtmlRenderingIsALosslessRoundTripWithNoExecutableMarkup()
    {
        const string payload = "<script>alert(1)</script> & \" '";

        var result = OncologyTools.ReportBuild(
            payload, payload, sections: new[] { TableSection("Cells", new[] { "value" }, [payload]) },
            format: "Html");

        string title = Decode(Single(result.Content, @"<title>(?<v>.*?)</title>"));
        string heading = Decode(Single(result.Content, @"<h1>(?<v>.*?)</h1>"));
        string cell = Decode(Single(result.Content, @"<td>(?<v>.*?)</td>"));

        Assert.Multiple(() =>
        {
            Assert.That(title, Is.EqualTo(payload), "the title round-trips exactly");
            Assert.That(heading, Is.EqualTo(payload), "the h1 round-trips exactly");
            Assert.That(cell, Is.EqualTo(payload), "the table cell round-trips exactly");
            Assert.That(result.Content, Does.Not.Contain("<script"),
                "nothing the caller supplied became a script element");
        });

        static string Single(string content, string pattern)
        {
            var match = Regex.Match(content, pattern, RegexOptions.Singleline);
            Assert.That(match.Success, Is.True, $"the rendered HTML has no {pattern} to read back");
            return match.Groups["v"].Value;
        }

        // Inverse of the output encoding, '&' last so no decoded entity is decoded twice.
        static string Decode(string encoded) => encoded
            .Replace("&lt;", "<", StringComparison.Ordinal)
            .Replace("&gt;", ">", StringComparison.Ordinal)
            .Replace("&quot;", "\"", StringComparison.Ordinal)
            .Replace("&#39;", "'", StringComparison.Ordinal)
            .Replace("&amp;", "&", StringComparison.Ordinal);
    }

    #endregion

    #region report_sequence_analysis / report_comparison

    // M46 - the two factory tools delegate faithfully: they render the metadata the factory adds
    // ("Sequence Length", "Number of Sequences") and the motif / identity values they were given.
    [Test]
    public void M46_TheTwoFactoryToolsDelegateFaithfully()
    {
        var analysis = OncologyTools.ReportSequenceAnalysis(
            "pUC19 fragment", "ACGTACGTAC", 0.3, 0.2, 0.2, 0.3, 0.4,
            motifs: new[] { new MotifHitDto("TATA box", 3), new MotifHitDto("CAAT box", 7) },
            format: "Markdown");

        var comparison = OncologyTools.ReportComparison(
            "Three variants",
            new[]
            {
                new NamedSequenceDto("a", "ACGT"),
                new NamedSequenceDto("b", "ACGA"),
                new NamedSequenceDto("c", "ACGC"),
            },
            identityScore: 0.75, format: "Markdown");

        Assert.Multiple(() =>
        {
            Assert.That(analysis.Content, Does.Contain("Sequence Length"),
                "CreateSequenceAnalysisReport adds the Sequence Length metadata");
            Assert.That(analysis.Content, Does.Contain("TATA box").And.Contain("CAAT box"),
                "the motifs given are rendered in the Detected Motifs table");
            Assert.That(analysis.Content, Does.Contain("pUC19 fragment"),
                "the report title carries the sequence name");
            Assert.That(analysis.SectionCount, Is.EqualTo(3),
                "the factory adds a statistics, a sequence and a motif-table section");

            Assert.That(comparison.Content, Does.Contain("Number of Sequences"),
                "CreateComparisonReport adds the Number of Sequences metadata");
            Assert.That(comparison.Content, Does.Contain("75"),
                "the identity score is rendered as the percentage the factory formats (P2)");
            Assert.That(comparison.SectionCount, Is.EqualTo(2),
                "the factory adds a summary table and an alignment view");
        });
    }

    #endregion

    #region Binding and schema (M51, M54, M56)

    private static readonly string[] ReportToolNames =
        { "report_build", "report_sequence_analysis", "report_comparison" };

    private static MethodInfo ToolMethod(string toolName) =>
        typeof(OncologyTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name == toolName);

    // M51 - the gold-standard binding shape, including the research-grade statement this server appends to
    // every description.
    [TestCaseSource(nameof(ReportToolNames))]
    public void M51_ToolSchemaIsGoldStandard(string toolName)
    {
        var method = ToolMethod(toolName);
        var attribute = method.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty, "non-empty Title");
            Assert.That(attribute.ReadOnly, Is.True, "no report tool writes anything (INV-23)");
            string description = method.GetCustomAttribute<DescriptionAttribute>()!.Description;
            Assert.That(description, Is.Not.Empty, "non-empty tool description");
            Assert.That(description, Does.Contain("research-grade").IgnoreCase,
                "the research-grade statement travels with the value");
            foreach (var parameter in method.GetParameters())
            {
                Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty, $"{toolName}.{parameter.Name} must carry a [Description]");
            }
        });
    }

    // M54 / INV-4 - null and empty required arguments are refused before anything is built.
    [Test]
    public void M54_NullAndEmptyInputsAreRefusedBeforeDelegation()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyTools.ReportBuild(null!), Throws.ArgumentNullException);
            Assert.That(() => OncologyTools.ReportBuild(""), Throws.ArgumentException, "a report needs a title");
            Assert.That(() => OncologyTools.ReportSequenceAnalysis(null!, "ACGT", 0, 0, 0, 0, 0),
                Throws.ArgumentNullException);
            Assert.That(() => OncologyTools.ReportSequenceAnalysis("n", null!, 0, 0, 0, 0, 0),
                Throws.ArgumentNullException);
            Assert.That(() => OncologyTools.ReportComparison("t", null!), Throws.ArgumentNullException);
            Assert.That(() => OncologyTools.ReportComparison("t", Array.Empty<NamedSequenceDto>()),
                Throws.ArgumentException, "a comparison needs at least one sequence");
        });
    }

    // M56 / INV-27 - nothing a report result carries is an absolute path or an identity: the content is
    // built from the caller's own strings and the stamped instant only.
    [Test]
    public void M56_NoResultFieldLeaksAPathOrAnIdentity()
    {
        var result = OncologyTools.ReportBuild("No identity", format: "Json");

        Assert.Multiple(() =>
        {
            Assert.That(result.Content, Does.Not.Contain("/home/"), "INV-27: no absolute path in a result");
            Assert.That(result.Content, Does.Not.Contain("@"), "INV-27: no e-mail-shaped string in a result");
            Assert.That(result.Content, Does.Not.Contain(TestContext.CurrentContext.TestDirectory),
                "INV-27: the rendering never names the process's own directory");
        });
    }

    #endregion
}

/// <summary>
/// M52 / INV-28 for the five cross-cutting tools of this unit in the Oncology server:
/// <c>docs/mcp/tools/oncology/&lt;tool&gt;.md</c> and <c>.mcp.json</c> exist and agree with the binding.
/// </summary>
[TestFixture]
public sealed class ReportAndLimitationToolDocsTests : Seqeron.Mcp.Tests.Contracts.GapToolDocsContractTestsBase
{
    protected override Type ToolsType => typeof(OncologyTools);

    protected override string DocsFolder => "oncology";

    protected override string[] DocumentedGapTools { get; } =
    {
        "report_build", "report_sequence_analysis", "report_comparison",
        "limitation_list", "limitation_describe",
    };
}
