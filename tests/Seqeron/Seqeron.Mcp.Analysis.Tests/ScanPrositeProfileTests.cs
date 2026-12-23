using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>scan_prosite_profile</c> MCP tool. Expected matches: <c>pfsearch</c> 2.3 and <c>pfscan</c> 2.3
/// (pftools 3.2.12, <c>-f -x -z -l</c>) with one entry of the synthetic profiles as the profile file and one sequence of
/// prosite_profile_sequences.fa; positions minus 1.
/// </summary>
[TestFixture]
public class ScanPrositeProfileTests
{
    /// <summary>The entry of one profile of the synthetic file, from its ID line to the closing //.</summary>
    private static string Profile(string accession) =>
        OracleData.ReadAllText("prosite_profile_synthetic.dat").ReplaceLineEndings("\n")
            .Split("//\n").Single(e => e.Contains($"\nAC   {accession};")) + "//\n";

    private static string Sequence(string name) => string.Concat(
        OracleData.ReadAllText("prosite_profile_sequences.fa").ReplaceLineEndings("\n")
            .Split('>', StringSplitOptions.RemoveEmptyEntries)
            .Single(r => r.StartsWith(name + "\n", StringComparison.Ordinal))
            .Split('\n')[1..]);

    private static string Format(ScanPrositeProfileResult result) => string.Join(" ", result.Matches.Select(m =>
        string.Create(CultureInfo.InvariantCulture,
            $"{m.Start}-{m.End}:{m.RawScore}:{m.NormalizedScore:F3}:{(m.Level?.ToString(CultureInfo.InvariantCulture) ?? "NA")}")));

    [Test]
    public void ScanPrositeProfile_Defaults_EqualPfsearch()
    {
        string sequence = Sequence("SYN00011_a");

        var result = AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00011"));

        Assert.Multiple(() =>
        {
            Assert.That((result.Accession, result.Id, result.Description, result.ProfileLength, result.Circular),
                Is.EqualTo(("SYN00011", "SYN_DOMAIN", "Synthetic profile SYN_DOMAIN.", 14, false)));
            Assert.That(Format(result), Is.EqualTo("7-20:948:15.454:0 28-41:695:11.660:0 42-55:661:11.149:0"));
            var match = result.Matches[0];
            Assert.That((match.Sequence, match.LevelText, match.ProfileStart, match.ProfileEnd, match.Alignment),
                Is.EqualTo((sequence[7..21], "!", 1, 14, "VTDVEEEGVKTAMC")));
        });
    }

    // pfsearch -u; pfsearch -C 690; pfsearch -r.
    [Test]
    public void ScanPrositeProfile_ScanOptions_EqualPfsearch()
    {
        string sequence = Sequence("SYN00011_a");
        string profile = Profile("SYN00011");

        var best = AnalysisTools.ScanPrositeProfile(sequence, profile, bestOnly: true);
        var rawCutOff = AnalysisTools.ScanPrositeProfile(sequence, profile, rawCutOff: 690);
        var raw = AnalysisTools.ScanPrositeProfile(sequence, profile, useRawScores: true);

        Assert.Multiple(() =>
        {
            Assert.That(Format(best), Is.EqualTo("7-20:948:15.454:0"));
            Assert.That(Format(rawCutOff), Is.EqualTo("7-20:948:15.454:0 28-41:695:11.660:0"));
            Assert.That(Format(raw), Is.EqualTo("7-20:948::0 28-41:695::0 42-55:661::0"));
            Assert.That(raw.Matches.Select(m => m.NormalizedScore), Is.All.Null);
        });
    }

    // pfscan -C0 / -C-1 (cut-off level); pfscan -a -u (best match below every cut-off).
    [Test]
    public void ScanPrositeProfile_Levels_EqualPfscan()
    {
        string sequence = Sequence("SYN00012_b");

        var counted = AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00012"));
        var weak = AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00012"), level: -1);
        var below = AnalysisTools.ScanPrositeProfile(
            Sequence("SYN00012_a"), Profile("SYN00011"), bestOnly: true, rawCutOff: int.MinValue);

        Assert.Multiple(() =>
        {
            Assert.That(Format(counted), Is.EqualTo("45-63:754:12.544:0"));
            Assert.That(Format(weak), Is.EqualTo("0-14:405:7.309:-1 23-34:319:6.019:-1 45-63:754:12.544:0"));
            Assert.That(weak.Matches[0].Alignment, Is.EqualTo("KYNEdikNFFAIYII"));
            Assert.That(Format(below), Is.EqualTo("23-41:22:1.565:NA"));
            Assert.That((below.Matches[0].Level, below.Matches[0].LevelText), Is.EqualTo(((int?)null, "")));
        });
    }

    // pfsearch and pfsearch -M1: mode -1 (PRIORITY=1) has no cut-off at level 0, so mode 1 is used.
    [Test]
    public void ScanPrositeProfile_NormalizationMode_EqualsPfsearchM()
    {
        string sequence = Sequence("SYN00017_a");
        const string expected = "8-17:714:11.944:0 23-42:610:10.384:0";

        Assert.Multiple(() =>
        {
            Assert.That(Format(AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00017"))), Is.EqualTo(expected));
            Assert.That(Format(AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00017"), normalizationMode: 1)),
                Is.EqualTo(expected));
            Assert.Throws<ArgumentException>(
                () => AnalysisTools.ScanPrositeProfile(sequence, Profile("SYN00017"), normalizationMode: -1));
        });
    }

    // Only the MA lines are needed, as in a minimal .prf file; CR LF line ends and a header block are accepted.
    [Test]
    public void ScanPrositeProfile_BareMatrix_And_Header()
    {
        string sequence = Sequence("SYN00016_a");
        string entry = Profile("SYN00016");
        string bare = string.Join("\r\n", entry.Split('\n').Where(l => l.StartsWith("MA   ", StringComparison.Ordinal)));

        var full = AnalysisTools.ScanPrositeProfile(sequence, "CC   header\n//\n" + entry);
        var minimal = AnalysisTools.ScanPrositeProfile(sequence, bare);

        Assert.Multiple(() =>
        {
            Assert.That(Format(full), Is.EqualTo("0-68:2370:36.785:0"));
            Assert.That((full.Circular, full.Matches[0].ProfileStart), Is.EqualTo((true, 9)));
            Assert.That(Format(minimal), Is.EqualTo(Format(full)));
            Assert.That((minimal.Accession, minimal.Id), Is.EqualTo(("", "")));
        });
    }

    [Test]
    public void ScanPrositeProfile_InvalidInput_Throws()
    {
        string profile = Profile("SYN00011");

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeProfile("", profile));
            Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeProfile(null!, profile));
            Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeProfile("ACD", " "));
            Assert.Throws<FormatException>(() => AnalysisTools.ScanPrositeProfile("ACD", "CC   no profile\n//\n"));
            Assert.Throws<FormatException>(() => AnalysisTools.ScanPrositeProfile("ACD", profile + profile));
            Assert.Throws<FormatException>(() => AnalysisTools.ScanPrositeProfile("ACD", "ID   X; PATTERN.\nMA   /M:;\n"));
            Assert.Throws<FormatException>(() => AnalysisTools.ScanPrositeProfile("ACD", "MA   /M: SY='A';\n"));
        });
    }
}
