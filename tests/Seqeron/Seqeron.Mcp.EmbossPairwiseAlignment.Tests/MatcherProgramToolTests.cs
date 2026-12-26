// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;
using Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tests;

/// <summary>matcher_program (B09 WP104, R15-5): the MCP tool of <see cref="EmbossPairwisePrograms.MatcherProgram"/>, which had no tool (found by the reachability test of Seqeron.Mcp.ProgramReachability.Tests).</summary>
[TestFixture]
public class MatcherProgramToolTests
{
    // topn_oracle.tsv line 46 (B09 F145): matcher -alternatives 6 -gapopen 8 -gapextend 2 on EDNAFULL reports the scores 55,38,21,16,13,11
    private const string A = "GCTCTAAATTTTGTAGCTCTAATT", B = "TTCGCTCTAAATTTC";

    [Test]
    public void Result_EqualsTheDirectProgramCall_AndTheRecordedScores()
    {
        var tool = EmbossPairwiseAlignmentTools.MatcherProgram(A, B, gapOpen: 8, gapExtend: 2, alternatives: 6);
        var direct = EmbossPairwisePrograms.MatcherProgram(new EmbossSequence("a", A), new EmbossSequence("b", B), null, 8, 2, 6);
        Assert.That(tool.Count, Is.EqualTo(6));
        Assert.That(tool.Alignments.Select(x => x.Score), Is.EqualTo(new[] { 55.0, 38, 21, 16, 13, 11 }));
        Assert.That(tool.Alignments.Select(x => x.AlignedSequence1), Is.EqualTo(direct.Alignments.Select(x => x.First.Row)));
        Assert.That(tool.Alignments.Select(x => x.AlignedSequence2), Is.EqualTo(direct.Alignments.Select(x => x.Second.Row)));
        Assert.That(tool.Alignments.Select(x => x.Offset1), Is.EqualTo(direct.Alignments.Select(x => x.First.Offset)));
        Assert.That(tool.ErrorText, Is.EqualTo(direct.ErrorText));
        Assert.That(tool.StandardError, Is.EqualTo(direct.StandardError));
        Assert.That(tool.Formatted, Is.Null);
    }

    [Test]
    public void Defaults_AreTheProgramDefaults_AndNamesAreUsed()
    {
        var tool = EmbossPairwiseAlignmentTools.MatcherProgram(A, B, names: ["first", "second"]);
        var direct = EmbossPairwisePrograms.MatcherProgram(new EmbossSequence("first", A), new EmbossSequence("second", B));
        Assert.That(tool.Alignments, Has.Length.EqualTo(1));
        Assert.That(tool.Alignments[0].Name1, Is.EqualTo("first"));
        Assert.That(tool.Alignments[0].Score, Is.EqualTo(direct.Alignments[0].Score));
        Assert.That(tool.Alignments[0].AlignedSequence1, Is.EqualTo(direct.Alignments[0].First.Row));
    }

    [Test]
    public void Format_WritesAllAlignments_WithTheMatcherHeader()
    {
        var tool = EmbossPairwiseAlignmentTools.MatcherProgram(A, B, gapOpen: 8, gapExtend: 2, alternatives: 2, format: "pair");
        Assert.That(tool.Formatted, Does.Contain("# Program: matcher"));
        Assert.That(tool.Formatted, Does.Contain("# Matrix: EDNAFULL"));
        Assert.That(System.Text.RegularExpressions.Regex.Matches(tool.Formatted!, "# Score: ").Count, Is.EqualTo(2));
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.MatcherProgram(A, B, format: "nonsense"));
    }

    [Test]
    public void SequenceQualifiers_CutTheRange_AsTheProgramDoes()
    {
        var plain = EmbossPairwiseAlignmentTools.MatcherProgram(A, B);
        var cut = EmbossPairwiseAlignmentTools.MatcherProgram(A, B, sequenceQualifiers: "-sbegin1 5 -send1 20");
        var direct = EmbossPairwisePrograms.MatcherProgram(
            new EmbossSequence("a", A, "", EmbossSequenceQualifiers.ParseInputs("matcher", "-sbegin1 5 -send1 20")[0]), new EmbossSequence("b", B));
        Assert.That(cut.Alignments[0].Score, Is.EqualTo(direct.Alignments[0].Score));
        Assert.That(cut.Alignments[0].AlignedSequence1, Is.EqualTo(direct.Alignments[0].First.Row));
        Assert.That(cut.Alignments[0].Offset1, Is.EqualTo(direct.Alignments[0].First.Offset));
        Assert.That(plain.Alignments, Is.Not.Empty);
    }

    [Test]
    public void ProgramRefusals_PassThrough()
    {
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.MatcherProgram(A, B, gapOpen: 8.5), "non-integer gapopen");
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.MatcherProgram(A, B, gapExtend: 0.5), "non-integer gapextend");
        Assert.Throws<InvalidOperationException>(() => EmbossPairwiseAlignmentTools.MatcherProgram("AC", "AC", alternatives: 5), "fewer alignments than -alternatives");
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.MatcherProgram("", B));
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.MatcherProgram(A, B, matrix: "NO_SUCH_MATRIX"));
    }

    [Test]
    public void NegativePenalty_IsResetWithTheProgramsWarning()
    {
        var tool = EmbossPairwiseAlignmentTools.MatcherProgram(A, B, gapOpen: -1);
        var direct = EmbossPairwisePrograms.MatcherProgram(new EmbossSequence("a", A), new EmbossSequence("b", B), null, -1);
        Assert.That(tool.StandardError, Is.EqualTo(direct.StandardError));
        Assert.That(tool.StandardError, Does.Contain("reset to"));
    }

    [Test]
    public void Cancellation_IsHonoured()
    {
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string big = string.Concat(Enumerable.Repeat(A, 200));
        Assert.Throws<OperationCanceledException>(() => EmbossPairwiseAlignmentTools.MatcherProgram(big, big, cancellationToken: cts.Token));
    }
}
