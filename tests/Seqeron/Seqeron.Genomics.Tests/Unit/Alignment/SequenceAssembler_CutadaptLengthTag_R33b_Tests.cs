// ASSEMBLY-TRIM-001 R33b: group references in cutadapt --length-tag (the F2550 limitation). Sources: cutadapt modifiers.py LengthTagModifier (re.sub with the
// tag as pattern and tag + length as template), CPython re/_parser.py parse_template.
// Oracle: tools/review/oracles/B10/cutadapt_length_tag_real_oracle.py (apt cutadapt 4.4).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptLengthTag_R33b_Tests
{
    private static string Tagged(string tag, string name, int length) => SequenceAssembler.RunCutadaptPipeline(
        new[] { new SequenceAssembler.SequencingRead(name, new string('A', length), new string('I', length)) }, null,
        new SequenceAssembler.CutadaptPipelineOptions { LengthTag = tag }).Reads[0].Read1.Name;

    [Test]
    public void LengthTag_GroupsAndTemplateEscapes_EqualRealCutadapt()
    {
        int rows = 0, changed = 0, failed = 0;
        var differences = new List<string>();
        foreach (var row in OracleData.ReadRows("cutadapt_length_tag_real_oracle.jsonl"))
        {
            string tag = row.GetProperty("tag").GetString()!, name = row.GetProperty("name").GetString()!;
            int length = row.GetProperty("length").GetInt32();
            string? expected = row.GetProperty("newName").ValueKind == JsonValueKind.Null ? null : row.GetProperty("newName").GetString();
            string? got;
            try
            {
                got = Tagged(tag, name, length);
            }
            catch (ArgumentException)
            {
                got = null;
            }

            if (got != expected) differences.Add($"{tag} | {name} | {length}: {got ?? "<error>"} != {expected ?? "<error>"}");
            rows++;
            if (expected is null) failed++;
            else if (expected != name) changed++;
        }

        Assert.That(differences, Is.Empty, string.Join("\n", differences.Take(15)));
        Assert.That(rows, Is.GreaterThanOrEqualTo(1800));
        Assert.That(changed, Is.GreaterThan(150));
        Assert.That(failed, Is.GreaterThan(100));
    }

    /// <summary>F4053: the tag over the whole Python pattern syntax against CPython 3.12 <c>re</c>, called as cutadapt calls it
    /// (tools/review/oracles/B10/python_regex_length_tag_oracle.py, a subset of 139,450 equal rows); null = cutadapt fails.</summary>
    [Test]
    public void LengthTag_PythonPatternDialect_EqualsCPythonRe()
    {
        var rows = OracleData.ReadRows("python_regex_length_tag_oracle.jsonl");
        var differences = new List<string>();
        foreach (var row in rows)
        {
            string tag = row.GetProperty("tag").GetString()!, name = row.GetProperty("name").GetString()!;
            string? got;
            try
            {
                got = Tagged(tag, name, row.GetProperty("length").GetInt32());
            }
            catch (ArgumentException)
            {
                got = null;
            }

            if (got != row.GetProperty("newName").GetString()) differences.Add($"{tag} | {name}: {got ?? "<error>"}");
        }

        Assert.That(rows, Has.Count.EqualTo(3436));
        Assert.That(differences, Is.Empty, string.Join("\n", differences.Take(15)));
    }

    // one case per dialect difference; expected values from CPython 3.12
    [TestCase("x{,2}y", "r x{,2}y xy", "r x{,2}x{,2}y7 x{,2}y7")]
    [TestCase("[a-z-[b]]", "r [a-z-[b]] b]", "r [a-z-[b]] b]")]
    [TestCase("a++", "r a++ aaa", "r a++7++ a++7")]
    public void LengthTag_ReadsTheTagAsPython(string tag, string name, string expected) => Assert.That(Tagged(tag, name, 7), Is.EqualTo(expected));

    [TestCase(@"\p{L}")]
    [TestCase("(?<n>a)")]
    [TestCase(@"a\z")]
    [TestCase("(?i)len=")]
    [TestCase(@"\N{DIGIT ONE}")]
    public void LengthTag_WhatPythonRejects_IsRejected(string tag) => Assert.Throws<ArgumentException>(() => Tagged(tag, "r " + tag, 7));

    [Test]
    public void LengthTag_BackreferenceBeforeTheLength_TakesItsFirstDigit_AsInPython()
    {
        // Template "(a)|\1" + "7" is the two-digit reference \17 with one group: re.sub fails.
        Assert.Throws<ArgumentException>(() => Tagged(@"(a)|\1", @"r (a)|\1 a", 7));
        // \101 is an octal escape ('A') in the pattern and in the template.
        Assert.That(Tagged(@"(a)\101", @"r (a)\101 aA", 7), Is.EqualTo(@"r (a)\101 (a)A7"));
    }
}
