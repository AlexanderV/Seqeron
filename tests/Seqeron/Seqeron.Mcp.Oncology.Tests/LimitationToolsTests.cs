// MCP-GAP-001 - the guarded-limitation register as MCP tools (gap item 77): limitation_list,
// limitation_describe.
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md (S5, S17 item 3; dataset "limitation catalogue";
//   DEC-7, DEC-11)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M47-M50, S12; INV-24, INV-25, INV-26
// Source (read in the code under audit): src/Seqeron/Algorithms/Seqeron.Genomics.Core/LimitationPolicy.cs
//   - LimitationCatalog is the "Single source of truth for the runtime-guarded limitations";
//     LimitationInfo(Id, Category, MinimumMode, Branch, Summary, RelatedTo, Workaround, ReportPath);
//     LimitationCategory in {Irreducible, DataBlocked, Scope} "mirroring the sections of
//     docs/Validation/LIMITATIONS.md"; LimitationMode is declared "Ordered from least to most permissive:
//     Strict < Moderate < Permissive" with Moderate as "The default"; IsAllowed(id) is
//     "CurrentMode >= Get(id).MinimumMode"; Get of an unknown id throws KeyNotFoundException "whose
//     message lists the known ids".
// Source: docs/Validation/LIMITATIONS.md - the human-readable register the catalogue mirrors.
//
// The tests assert the structural facts the catalogue is DEFINED to have, never a hard-coded entry count:
// B27-B33 add entries, so a count assertion would be a false red (TestSpec M47).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// Binding tests of <c>limitation_list</c> and <c>limitation_describe</c>: the register is fully
/// enumerated, every id round-trips, an unknown id is refused with the known ids named, and
/// <c>AllowedUnderCurrentMode</c> tracks the declared permissiveness order in all three modes.
/// </summary>
[TestFixture]
public sealed class LimitationToolsTests
{
    // M47 / INV-24 - the register is fully enumerated: one entry per catalogue key, TotalCount equal to the
    // entry count, every id non-empty, unique and equal to its dictionary key, every text field non-empty,
    // and the two enumerations rendered as declared names.
    [Test]
    public void M47_TheRegisterIsFullyEnumerated()
    {
        var result = OncologyTools.LimitationList();

        Assert.Multiple(() =>
        {
            Assert.That(result.Limitations.Select(l => l.Id),
                Is.EquivalentTo(LimitationCatalog.Entries.Keys),
                "INV-24: one entry per LimitationCatalog.Entries key - the catalogue is the single source of truth");
            Assert.That(result.TotalCount, Is.EqualTo(result.Limitations.Count),
                "TotalCount is the number of entries returned");
            Assert.That(result.Limitations.Select(l => l.Id), Is.Unique, "INV-24: ids are unique");
            Assert.That(result.CurrentMode, Is.EqualTo(LimitationPolicy.CurrentMode.ToString()),
                "the mode in force is reported so a model can see it BEFORE calling a guarded tool");

            string[] categories = Enum.GetNames<LimitationCategory>();
            string[] modes = Enum.GetNames<LimitationMode>();
            foreach (var entry in result.Limitations)
            {
                Assert.That(entry.Id, Is.Not.Empty, "INV-24: a non-empty id");
                Assert.That(entry.Summary, Is.Not.Empty, $"{entry.Id}: a non-empty Summary");
                Assert.That(entry.RelatedTo, Is.Not.Empty, $"{entry.Id}: a non-empty RelatedTo (the blocker)");
                Assert.That(entry.Workaround, Is.Not.Empty, $"{entry.Id}: a non-empty Workaround");
                Assert.That(entry.ReportPath, Is.Not.Empty, $"{entry.Id}: a non-empty ReportPath");
                Assert.That(entry.Branch, Is.Not.Empty, $"{entry.Id}: a non-empty Branch");
                Assert.That(categories, Does.Contain(entry.Category),
                    $"{entry.Id}: Category is one of {string.Join(", ", categories)}");
                Assert.That(modes, Does.Contain(entry.MinimumMode),
                    $"{entry.Id}: MinimumMode is one of {string.Join(", ", modes)}");
            }
        });
    }

    // M48 / INV-25 / INV-3 - describe round-trips every id: the entry it returns equals the catalogue's
    // own record field for field, with no re-derivation in the binding.
    [Test]
    public void M48_DescribeRoundTripsEveryCatalogueId()
    {
        Assert.Multiple(() =>
        {
            foreach (var (key, expected) in LimitationCatalog.Entries)
            {
                var described = OncologyTools.LimitationDescribe(key).Limitation;

                Assert.That(described.Id, Is.EqualTo(key), $"{key}: the id equals its dictionary key");
                Assert.That(described.Category, Is.EqualTo(expected.Category.ToString()), $"{key}: Category");
                Assert.That(described.MinimumMode, Is.EqualTo(expected.MinimumMode.ToString()), $"{key}: MinimumMode");
                Assert.That(described.Branch, Is.EqualTo(expected.Branch), $"{key}: Branch");
                Assert.That(described.Summary, Is.EqualTo(expected.Summary), $"{key}: Summary");
                Assert.That(described.RelatedTo, Is.EqualTo(expected.RelatedTo), $"{key}: RelatedTo");
                Assert.That(described.Workaround, Is.EqualTo(expected.Workaround), $"{key}: Workaround");
                Assert.That(described.ReportPath, Is.EqualTo(expected.ReportPath), $"{key}: ReportPath");
            }
        });
    }

    // M49 - an unknown id is refused, and the error names the known ids so the model can self-correct
    // (LimitationCatalog.Get throws KeyNotFoundException "whose message lists the known ids").
    [Test]
    public void M49_UnknownIdIsRefusedAndNamesTheKnownIds()
    {
        var thrown = Assert.Catch(() => OncologyTools.LimitationDescribe("NOT-A-UNIT-999"))!;

        Assert.Multiple(() =>
        {
            Assert.That(thrown.Message, Does.Contain("NOT-A-UNIT-999"), "the offending id is named");
            Assert.That(thrown.Message, Does.Contain(LimitationCatalog.Entries.Keys.First()),
                "the known ids are listed, so the model can correct itself without guessing");
        });
    }

    // M50 / INV-25 - AllowedUnderCurrentMode is exactly the mode comparison the library performs
    // (IsAllowed = CurrentMode >= MinimumMode), in each of the three declared modes, for every id. The
    // enum's declared ordinal order IS the permissiveness order: Strict(0) < Moderate(1) < Permissive(2).
    [Test]
    [NonParallelizable]
    public void M50_AllowedUnderCurrentModeTracksTheModeComparison()
    {
        Assert.Multiple(() =>
        {
            foreach (var mode in Enum.GetValues<LimitationMode>())
            {
                using (LimitationPolicy.Use(mode))
                {
                    foreach (var (key, entry) in LimitationCatalog.Entries)
                    {
                        var result = OncologyTools.LimitationDescribe(key);

                        Assert.That(result.CurrentMode, Is.EqualTo(mode.ToString()),
                            $"{key}: the scoped mode is echoed");
                        Assert.That(result.AllowedUnderCurrentMode, Is.EqualTo(mode >= entry.MinimumMode),
                            $"{key} under {mode}: IsAllowed is CurrentMode >= MinimumMode " +
                            $"(the entry's minimum is {entry.MinimumMode}; the enum is declared " +
                            "Strict(0) < Moderate(1) < Permissive(2))");
                    }
                }
            }
        });
    }

    // S12 - the catalogue filters are subsets whose every entry matches the filter, and an unknown filter
    // value is refused with the declared names listed.
    [Test]
    public void S12_CatalogueFiltersAreMatchingSubsets()
    {
        var all = OncologyTools.LimitationList();
        var byCategory = OncologyTools.LimitationList(category: "DataBlocked");
        var byMode = OncologyTools.LimitationList(minimumMode: "Permissive");

        Assert.Multiple(() =>
        {
            Assert.That(byCategory.Limitations.Select(l => l.Id), Is.SubsetOf(all.Limitations.Select(l => l.Id)),
                "a filtered list is a subset of the unfiltered one");
            Assert.That(byCategory.Limitations.Select(l => l.Category), Is.All.EqualTo("DataBlocked"),
                "every entry of the filtered list matches the filter");
            Assert.That(byMode.Limitations.Select(l => l.Id), Is.SubsetOf(all.Limitations.Select(l => l.Id)),
                "a filtered list is a subset of the unfiltered one");
            Assert.That(byMode.Limitations.Select(l => l.MinimumMode), Is.All.EqualTo("Permissive"),
                "every entry of the filtered list matches the filter");
            Assert.That(byCategory.TotalCount, Is.EqualTo(byCategory.Limitations.Count),
                "TotalCount describes the list returned");

            Assert.That(() => OncologyTools.LimitationList(category: "NotACategory"), Throws.ArgumentException,
                "an unknown category is refused with the declared names listed");
            Assert.That(() => OncologyTools.LimitationList(minimumMode: "NotAMode"), Throws.ArgumentException,
                "an unknown mode is refused with the declared names listed");
        });
    }

    // M55 / INV-26 - no tool of this unit changes the process-wide policy: the default mode is the same
    // after the whole fixture as before it, and neither limitation tool exposes a mode switch to the model.
    [Test]
    public void M55_NoToolChangesThePolicyOrExposesAModeSwitch()
    {
        var before = LimitationPolicy.DefaultMode;

        OncologyTools.LimitationList();
        OncologyTools.LimitationDescribe(LimitationCatalog.Entries.Keys.First());

        Assert.Multiple(() =>
        {
            Assert.That(LimitationPolicy.DefaultMode, Is.EqualTo(before),
                "INV-26: reporting the register never changes it");
            foreach (string toolName in new[] { "limitation_list", "limitation_describe" })
            {
                var names = ToolMethod(toolName).GetParameters().Select(p => p.Name!).ToList();
                Assert.That(names, Has.None.EqualTo("mode").And.None.EqualTo("defaultMode"),
                    $"{toolName} must not let the model loosen the policy; limitation_describe REPORTS the " +
                    "mode in force, it does not set it");
            }
        });
    }

    #region Binding and schema (M51, M54, M56)

    private static readonly string[] LimitationToolNames = { "limitation_list", "limitation_describe" };

    private static MethodInfo ToolMethod(string toolName) =>
        typeof(OncologyTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name == toolName);

    // M51 - the gold-standard binding shape, including the research-grade statement.
    [TestCaseSource(nameof(LimitationToolNames))]
    public void M51_ToolSchemaIsGoldStandard(string toolName)
    {
        var method = ToolMethod(toolName);
        var attribute = method.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty, "non-empty Title");
            Assert.That(attribute.ReadOnly, Is.True, "reading the register writes nothing");
            string description = method.GetCustomAttribute<DescriptionAttribute>()!.Description;
            Assert.That(description, Does.Contain("research-grade").IgnoreCase,
                "the research-grade statement travels with the value");
            foreach (var parameter in method.GetParameters())
            {
                Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty, $"{toolName}.{parameter.Name} must carry a [Description]");
            }
        });
    }

    // M54 / INV-4 - a null or empty id is refused before the catalogue is read.
    [Test]
    public void M54_NullAndEmptyIdAreRefusedBeforeDelegation()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyTools.LimitationDescribe(null!), Throws.ArgumentNullException);
            Assert.That(() => OncologyTools.LimitationDescribe(""), Throws.ArgumentException,
                "an empty id is no id");
            Assert.That(() => OncologyTools.LimitationDescribe("   "), Throws.ArgumentException,
                "a whitespace id is no id");
        });
    }

    // M56 / INV-27 - the register's ReportPath is a repository-relative path, never an absolute one, and
    // nothing in a result identifies the caller.
    [Test]
    public void M56_ReportPathsAreRepositoryRelative()
    {
        var result = OncologyTools.LimitationList();

        Assert.Multiple(() =>
        {
            foreach (var entry in result.Limitations)
            {
                Assert.That(entry.ReportPath, Does.StartWith("docs/"),
                    $"{entry.Id}: INV-27 - the report path is repository-relative, never absolute");
                Assert.That(entry.ReportPath, Does.Not.Contain("/home/"),
                    $"{entry.Id}: INV-27 - no absolute path in a result");
            }
        });
    }

    #endregion
}
