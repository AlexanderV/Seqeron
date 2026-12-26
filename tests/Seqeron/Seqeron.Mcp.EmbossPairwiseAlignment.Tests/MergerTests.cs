// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tests;

/// <summary>merger (audit A3-13, B09 F139): EMBOSS merger 6.6.0. The tool delegates to EmbossPairwisePrograms.Merger; the 450-row oracle comparison lives in the library tests.</summary>
[TestFixture]
public class MergerTests
{
    [Test]
    public void Merger_MergesADovetailOverlap_AndListsTheConflict()
    {
        // run on merger 6.6.0 (default EDNAFULL, gapopen 50, gapextend 5): the 3' end of a and the 5' end of b overlap over 20 bases with one mismatch
        const string a = "GATTACAGATTACACCGGTTAACGTACGTTAGC";
        const string b = "CCGGTTCACGTACGTTAGCAAATTTGGGCCCAAA";
        var r = EmbossPairwiseAlignmentTools.Merger(a, b);
        Assert.Multiple(() =>
        {
            // merger prints "# Score: 86.0", the conflict "21 'A' 7 'c' 'A'" and the merged sequence below
            Assert.That(r.MergedSequence, Is.EqualTo("gattacagattacaccggttAacgtacgttagcaaatttgggcccaaa"));
            Assert.That(r.Conflicts.Select(c => (c.PositionA, c.BaseA, c.PositionB, c.BaseB, c.Using)), Is.EqualTo(new[] { (21, "A", 7, "c", "A") }));
            Assert.That(r.Score, Is.EqualTo(86.0));
        });
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.Merger("", "ACGT"));
        Assert.Throws<ArgumentOutOfRangeException>(() => EmbossPairwiseAlignmentTools.Merger("ACGT", "ACGT", gapOpen: 200));
    }

    /// <summary>B09 WP110d (F432): alignFormat / alignQualifiers run the program itself; -aformat debug is the trace of the alignment library (the 620-row oracle of EmbossPrograms_Oracle_Tests holds the byte comparison).</summary>
    [Test]
    public void Merger_WithAlignFormat_ReturnsTheTextOfTheProgram()
    {
        const string a = "GATTACAGATTACACCGGTTAACGTACGTTAGC";
        const string b = "CCGGTTCACGTACGTTAGCAAATTTGGGCCCAAA";
        var plain = EmbossPairwiseAlignmentTools.Merger(a, b);
        Assert.That(plain.Alignment, Is.Null, "without alignFormat the result is the one of the library function");
        var simple = EmbossPairwiseAlignmentTools.Merger(a, b, alignQualifiers: "-aglobal");
        var debug = EmbossPairwiseAlignmentTools.Merger(a, b, alignFormat: "debug");
        Assert.Multiple(() =>
        {
            Assert.That(simple.Alignment, Does.Contain("Conflicts:"), "the tail of the program: the conflict table");
            Assert.That(simple.MergedSequence, Is.EqualTo(plain.MergedSequence));
            Assert.That(debug.Alignment, Does.Contain("Trace").IgnoreCase.Or.Contain("Data"), "the trace of the alignment object");
            Assert.That(debug.Alignment, Does.Contain("Conflicts:"));
        });
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.Merger(a, b, alignFormat: "nosuchformat"));
    }
}
