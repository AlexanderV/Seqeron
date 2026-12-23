// MCP-GAP-001 - the coverage audit itself, kept live against the branch (M1-M3).
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md ("The item classification table", S1, S2, S4; L-1)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M1, M2, M3; INV-1, INV-2
// Source: docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md - "З 86 пронумерованих пунктів: 26 є (✅),
//   12 частково (🟡), 48 немає (❌)" (26 + 12 = the 38 audited items).
// Source: ALGORITHMS_CHECKLIST_V2.md row MCP-GAP-001 - "Audit unit: every item of the gap document
//   marked present or partial has an MCP tool or a recorded reason".
// Source: docs/mcp/MCP_STATUS.md - gold-standard tool definition (the [McpServerTool(Name=...)] binding).
// Source: Model Context Protocol specification 2026-07-28, "Tools" -
//   https://modelcontextprotocol.io/specification/2026-07-28/server/tools
//
// The audit is a point-in-time statement (Evidence L-1): B27-B33 land tools continuously, and two of the
// three roadmap candidates were already stale within six weeks. This fixture is the cheap half of the
// mitigation: it re-reads the Evidence classification table and the [McpServerTool(Name=...)]
// declarations of src/Seqeron/Mcp/** on every run, so a rename or a deletion turns the audit red instead
// of silently false. It needs no cross-project reference - it walks up from the test directory to the
// repository root exactly as Seqeron.Mcp.MolTools.Tests/Contracts/B07ToolDocsContractTests.cs does.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Text.RegularExpressions;
using NUnit.Framework;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// Keeps the MCP-GAP-001 coverage audit honest: every tool the Evidence classification table calls
/// EXPOSED still exists among the tool declarations, the table still has exactly one verdict for each of
/// the 38 audited items, and the thirteen tools the audit proposed are declared in the servers it named.
/// </summary>
[TestFixture]
public sealed class McpCoverageAuditTests
{
    // Evidence "The item classification table": 38 audited items (26 present + 12 partial of the gap
    // document), 32 EXPOSED / 5 NEEDS-TOOL / 1 NOT-EXPOSABLE.
    private const int AuditedItemCount = 38;
    private const int ExposedCount = 32;
    private const int NeedsToolCount = 5;
    private const int NotExposableCount = 1;

    // TestSpec section 2.2: the thirteen tools this unit adds, per server.
    private static readonly (string Tool, string Assembly)[] ProposedTools =
    {
        ("detect_svs", "Seqeron.Mcp.Annotation"),
        ("classify_sv", "Seqeron.Mcp.Annotation"),
        ("detect_cnv", "Seqeron.Mcp.Annotation"),
        ("find_breakpoints", "Seqeron.Mcp.Annotation"),
        ("refine_breakpoint", "Seqeron.Mcp.Annotation"),
        ("gff_extract_sequence", "Seqeron.Mcp.Parsers"),
        ("bed_extract_sequence", "Seqeron.Mcp.Parsers"),
        ("evaluate_gc_content", "Seqeron.Mcp.MolTools"),
        ("report_build", "Seqeron.Mcp.Oncology"),
        ("report_sequence_analysis", "Seqeron.Mcp.Oncology"),
        ("report_comparison", "Seqeron.Mcp.Oncology"),
        ("limitation_list", "Seqeron.Mcp.Oncology"),
        ("limitation_describe", "Seqeron.Mcp.Oncology"),
    };

    // Backticked tokens of the Tool(s) column that are NOT tool names. The Evidence spells the GC half of
    // gap item 62 as "reachable inside optimize_codons (parameters gc_target_min, gc_target_max,
    // gc_window)" and the structure half of item 64 as "strategy MinimizeSecondary with
    // secondary_scoring" - parameters, not tools - and item 80 as "call_invar_samples-side tools (...)",
    // naming the reference tool's subcommand rather than a tool of this repository.
    private static readonly HashSet<string> NotToolNames = new(StringComparer.Ordinal)
    {
        "gc_target_min", "gc_target_max", "gc_window", "secondary_scoring", "call_invar_samples",
    };

    private static readonly Regex ToolDeclaration =
        new(@"\[McpServerTool\(\s*Name\s*=\s*""(?<name>[a-z0-9_]+)""", RegexOptions.Compiled);

    private static readonly Regex TickedToken = new(@"`(?<token>[A-Za-z0-9_()/]+)`", RegexOptions.Compiled);

    private static string RepositoryRoot()
    {
        for (var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory); dir is not null; dir = dir.Parent)
        {
            if (Directory.Exists(Path.Combine(dir.FullName, "src", "Seqeron", "Mcp")) &&
                Directory.Exists(Path.Combine(dir.FullName, "docs", "Evidence")))
            {
                return dir.FullName;
            }
        }

        throw new DirectoryNotFoundException(
            "Neither src/Seqeron/Mcp nor docs/Evidence was found above the test directory.");
    }

    /// <summary>Every <c>[McpServerTool(Name = "...")]</c> declaration of <c>src/Seqeron/Mcp/**</c>, by project.</summary>
    private static Dictionary<string, HashSet<string>> DeclarationsByProject()
    {
        string mcp = Path.Combine(RepositoryRoot(), "src", "Seqeron", "Mcp");
        var byProject = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);

        foreach (string project in Directory.GetDirectories(mcp).OrderBy(p => p, StringComparer.Ordinal))
        {
            var names = new HashSet<string>(StringComparer.Ordinal);
            foreach (string file in Directory.GetFiles(project, "*.cs", SearchOption.AllDirectories))
            {
                // bin/ and obj/ hold generated copies of the same attributes.
                if (file.Contains($"{Path.DirectorySeparatorChar}obj{Path.DirectorySeparatorChar}", StringComparison.Ordinal) ||
                    file.Contains($"{Path.DirectorySeparatorChar}bin{Path.DirectorySeparatorChar}", StringComparison.Ordinal))
                {
                    continue;
                }

                foreach (Match match in ToolDeclaration.Matches(File.ReadAllText(file)))
                {
                    names.Add(match.Groups["name"].Value);
                }
            }

            byProject[Path.GetFileName(project)] = names;
        }

        return byProject;
    }

    /// <summary>The rows of the Evidence classification table: item number, verdict, Tool(s) cell.</summary>
    private static List<(string Item, string Verdict, string Tools)> ClassificationRows()
    {
        string evidence = File.ReadAllText(
            Path.Combine(RepositoryRoot(), "docs", "Evidence", "MCP-GAP-001-Evidence.md"));
        int start = evidence.IndexOf("## The item classification table", StringComparison.Ordinal);
        int end = evidence.IndexOf("## Documented Corner Cases", StringComparison.Ordinal);
        Assert.That(start, Is.GreaterThanOrEqualTo(0), "the Evidence has no classification table");
        Assert.That(end, Is.GreaterThan(start), "the Evidence classification table is not delimited");

        var rows = new List<(string, string, string)>();
        foreach (string line in evidence[start..end].Split('\n'))
        {
            if (!line.StartsWith('|'))
                continue;
            string[] cells = line.Split('|');
            if (cells.Length < 8)
                continue;

            string item = Strip(cells[1]);
            // The header row ("#") and the separator row ("---") are not item rows.
            if (!int.TryParse(item, out _))
                continue;

            rows.Add((item, Strip(cells[5]), cells[6]));
        }

        return rows;

        static string Strip(string cell) => cell.Replace("*", "", StringComparison.Ordinal).Trim();
    }

    private static string VerdictOf(string cell)
    {
        // A verdict cell may carry a parenthetical note ("NEEDS-TOOL (one half)",
        // "EXPOSED (roadmap candidate refuted)"). NOT-EXPOSABLE is tested first: it is not an EXPOSED.
        if (cell.StartsWith("NOT-EXPOSABLE", StringComparison.Ordinal)) return "NOT-EXPOSABLE";
        if (cell.StartsWith("NEEDS-TOOL", StringComparison.Ordinal)) return "NEEDS-TOOL";
        if (cell.StartsWith("EXPOSED", StringComparison.Ordinal)) return "EXPOSED";
        return cell;
    }

    /// <summary>Tool names named in a Tool(s) cell, expanding the <c>base(_a/_b)</c> shorthand.</summary>
    private static IEnumerable<string> ToolNamesIn(string cell)
    {
        foreach (Match match in TickedToken.Matches(cell))
        {
            string token = match.Groups["token"].Value;
            var shorthand = Regex.Match(token, @"^(?<base>[a-z0-9_]+)\((?<alts>[a-z0-9_/]*)\)$");
            if (shorthand.Success)
            {
                yield return shorthand.Groups["base"].Value;
                foreach (string alternative in shorthand.Groups["alts"].Value.Split('/'))
                {
                    if (alternative.Length > 0)
                        yield return shorthand.Groups["base"].Value + alternative;
                }
            }
            else if (Regex.IsMatch(token, "^[a-z0-9_]+$"))
            {
                yield return token;
            }
        }
    }

    // M1 - the audit table is live: every tool name the Evidence classification table names as the
    // evidence of an item still exists among the [McpServerTool(Name=...)] declarations (INV-1,
    // Evidence L-1). A rename or a deletion in any of the twelve servers turns this red.
    [Test]
    public void M1_EveryToolNamedByTheAuditIsStillDeclared()
    {
        var declared = DeclarationsByProject();
        var all = declared.Values.SelectMany(n => n).ToHashSet(StringComparer.Ordinal);
        var proposed = ProposedTools.Select(t => t.Tool).ToHashSet(StringComparer.Ordinal);

        var missing = new List<string>();
        foreach (var (item, _, tools) in ClassificationRows())
        {
            foreach (string tool in ToolNamesIn(tools).Distinct(StringComparer.Ordinal))
            {
                if (NotToolNames.Contains(tool) || proposed.Contains(tool) || all.Contains(tool))
                    continue;
                missing.Add($"gap item {item}: '{tool}'");
            }
        }

        Assert.That(missing, Is.Empty,
            "a tool the MCP-GAP-001 audit cited as the evidence of a gap item no longer exists among the " +
            "[McpServerTool(Name=...)] declarations of src/Seqeron/Mcp/**. Update the classification table " +
            "of docs/Evidence/MCP-GAP-001-Evidence.md (section \"The item classification table\") and " +
            "re-run the audit - the audit is a point-in-time statement (Evidence L-1). Missing: " +
            string.Join("; ", missing));

        // The per-project counts are recorded with the run, as the Evidence section S4 records them.
        foreach (var (project, names) in declared.OrderByDescending(p => p.Value.Count))
        {
            TestContext.Out.WriteLine($"{project}: {names.Count} tool declarations");
        }
    }

    // M2 - the audit is complete and exclusive: one verdict per audited item, counts 32 / 5 / 1 = 38
    // (INV-2; gap document "26 є (✅), 12 частково (🟡)" => 38 audited items).
    [Test]
    public void M2_AuditHasExactlyOneVerdictPerItemAndTheDocumentedCounts()
    {
        var rows = ClassificationRows();
        var verdicts = rows.Select(r => VerdictOf(r.Verdict)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(rows.Select(r => r.Item), Is.Unique,
                "each audited gap item has exactly one row, so no item carries two verdicts");
            Assert.That(rows, Has.Count.EqualTo(AuditedItemCount),
                "the gap document marks 26 items present and 12 partial (S1 item 2), so 38 items are audited");
            Assert.That(verdicts.Count(v => v == "EXPOSED"), Is.EqualTo(ExposedCount), "EXPOSED rows");
            Assert.That(verdicts.Count(v => v == "NEEDS-TOOL"), Is.EqualTo(NeedsToolCount), "NEEDS-TOOL rows");
            Assert.That(verdicts.Count(v => v == "NOT-EXPOSABLE"), Is.EqualTo(NotExposableCount),
                "NOT-EXPOSABLE rows (gap item 78, the one item that takes the recorded-reason branch)");
            Assert.That(verdicts.Where(v => v is "EXPOSED" or "NEEDS-TOOL" or "NOT-EXPOSABLE").ToList(),
                Has.Count.EqualTo(AuditedItemCount),
                "every row carries one of the three verdicts of the legend");
        });
    }

    // M3 - the five NEEDS-TOOL gaps are closed: the thirteen proposed tools are declared, each in the
    // server TestSpec section 2.2 names for it (the unit's definition: "a tool exists or the reason is
    // recorded").
    [Test]
    public void M3_TheThirteenProposedToolsAreDeclaredInTheNamedServers()
    {
        var declared = DeclarationsByProject();

        Assert.Multiple(() =>
        {
            foreach (var (tool, assembly) in ProposedTools)
            {
                Assert.That(declared.TryGetValue(assembly, out var names) && names.Contains(tool), Is.True,
                    $"MCP-GAP-001 proposes '{tool}' in {assembly} (TestSpec section 2.2); it is not declared there");
            }
        });
    }
}
