// MCP-ONCO-001 - shared input data of the oncology MCP delegation fixtures: the ONCO-ARTIFACT-001 R4/R5
// read-orientation site table whose learned priors and artifact posteriors were written by
// `gatk LearnReadOrientationModel` / `LearnReadOrientationModelEngine.computeResponsibilities` (GATK 4.6.1.0).
// Evidence: docs/Evidence/ONCO-ARTIFACT-001-Evidence.md (dataset of R4/R5), docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-ARTIFACT-001.md R4 / R5; tests/TestSpecs/MCP-ONCO-001.md rows D144 / D165
// Source: GATK 4.6.1.0 read-orientation artifact model (LearnReadOrientationModel, ReadOrientationFilter);
//   https://github.com/broadinstitute/gatk/tree/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/readorientation
// Transcribed unchanged from the ONCO-ARTIFACT-001 dataset; no value here comes from running this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// The read-orientation site groups of the ONCO-ARTIFACT-001 GATK oracle (R4): one tuple per distinct site,
/// repeated as many times as the group's site count.
/// </summary>
internal static class ReadOrientationModelData
{
    // (context, alternate base, refF1R2, refF2R1, altF1R2, altF2R1, otherAltCount, number of identical sites)
    private static readonly (string Context, string Alt, int RefF1R2, int RefF2R1, int AltF1R2, int AltF2R1, int Other, int Sites)[] SiteGroups =
    [
        ("CCG", "A", 20, 22, 0, 0, 0, 40),
        ("CCG", "A", 50, 48, 0, 0, 1, 25),
        ("CCG", "A", 150, 160, 0, 0, 0, 5),
        ("CCG", "A", 18, 20, 0, 1, 0, 6),
        ("CCG", "A", 30, 25, 0, 3, 0, 4),
        ("CCG", "A", 40, 41, 0, 2, 0, 3),
        ("CCG", "A", 25, 24, 1, 0, 0, 1),
        ("CCG", "A", 30, 30, 12, 11, 0, 2),
        ("CGG", "T", 33, 30, 0, 0, 0, 30),
        ("CGG", "T", 41, 39, 1, 0, 0, 5),
        ("CGG", "T", 28, 29, 4, 0, 0, 3),
        ("CGG", "T", 0, 0, 25, 27, 0, 1),
        ("ACG", "T", 35, 36, 0, 0, 0, 50),
        ("ACG", "T", 22, 20, 3, 0, 0, 4),
        ("CGT", "A", 27, 29, 0, 0, 0, 45),
        ("CGT", "A", 30, 31, 0, 2, 0, 3),
        ("CGT", "A", 20, 25, 9, 10, 0, 2),
        ("AGA", "T", 100, 110, 0, 0, 0, 20),
    ];

    /// <summary>The GATK oracle's site list, expanded to one entry per sequenced site.</summary>
    public static ReadOrientationSiteItem[] Sites() =>
    [
        .. SiteGroups.SelectMany(g => Enumerable.Repeat(
            new ReadOrientationSiteItem(g.Context, g.Alt, g.RefF1R2, g.RefF2R1, g.AltF1R2, g.AltF2R1, g.Other), g.Sites)),
    ];
}
