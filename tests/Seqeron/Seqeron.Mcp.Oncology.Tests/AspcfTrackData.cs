// MCP-ONCO-001 - shared ASPCF oracle dataset for the allele-specific segmentation tools.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md (rows S171/D171, S173/D173)
// Backing unit: ONCO-ASCAT-001 (dataset M-ASPCF-1)
// Source: ASCAT ascat.aspcf (VanLoo-lab/ascat master) run in R 4.3 on these exact 80 loci with
//   Germline_BAF = 0.5; the noise literals and the expected segmentation are the R-locked oracle recorded in
//   docs/Evidence/ONCO-ASCAT-001-Evidence.md (ASCAT R cross-check) and tests/TestSpecs/ONCO-ASCAT-001.md row
//   M-ASPCF-1. Reference: Van Loo et al. (2010), PNAS 107:16910; Nilsen et al. (2012), BMC Genomics 13:591
//   (PCF/ASPCF dynamic programme). https://doi.org/10.1073/pnas.1009843107
// Research-grade, alpha, not for clinical or diagnostic use.

using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

internal static class AspcfTrackData
{
    // 4-decimal literals shared with the R cross-check (ONCO-ASCAT-001 Evidence, "ASCAT R cross-check").
    private static readonly double[] LogRNoise = { -0.0453, -0.0731, 0.1381, -0.0817, -0.0632, 0.1167, -0.0624, -0.1293, 0.0513, -0.0016, -0.0042, -0.039, -0.0982, -0.1934, 0.1133, -0.0558, 0.0104, 0.0412, -0.0503, -0.16, -0.2202, 0.1674, -0.0273, -0.1205, 0.0077, -0.0957, -0.0398, -0.0175, -0.0372, -0.0352, 0.0519, 0.0563, 0.0991, -0.12, -0.1088, -0.0052, 0.0256, 0.0508, -0.0206, 0.0331, -0.0893, -0.1283, -0.1238, -0.0852, -0.1075, -0.0466, -0.0233, 0.0351, 0.0796, -0.0397, 0.1226, -0.1288, -0.0112, 0.0451, -0.1349, 0.0402, 0.1099, 0.1532, -0.0676, 0.0155, 0.0646, 0.1728, -0.1561, 0.0349, -0.1101, -0.0692, -0.0067, 0.0384, 0.2818, -0.0153, 0.1269, -0.0723, -0.0398, 0.0733, -0.0551, 0.104, -0.0577, 0.1, 0.0129, 0.0861 };

    private static readonly double[] BafNoise = { 0.0551, -0.043, 0.0313, 0.0063, 0.0189, -0.0093, 0.0282, -0.0104, 0.0366, 0.0327, -0.0089, 0.0162, 0.0422, -0.0015, -0.0042, 0.0176, 0.0547, 0.0701, -0.0727, 0.0183, -0.0305, -0.0791, -0.0044, -0.0028, -0.0073, -0.0053, -0.0095, -0.0097, 0.0231, 0.0169, 0.0052, -0.024, -0.0048, -0.0044, -0.0019, -0.0138, 0.0083, -0.0535, -0.0493, 0.0487, -0.0337, -0.0589, 0.0278, -0.044, -0.0299, -0.0028, 0.0535, 0.0257, -0.0473, -0.0817, 0.0147, 0.0468, -0.0068, -0.0375, -0.0206, 0.0489, -0.0407, -0.0614, -0.0107, -0.0145, -0.0128, -0.0009, 0.0529, -0.0075, 0.0448, 0.0199, -0.0101, -0.0299, -0.0394, 0.0183, 0.0099, 0.0669, 0.004, -0.0395, -0.0178, -0.0445, 0.0081, 0.0025, 0.0197, 0.0157 };

    private static readonly int[] BafSign = { 1, -1, -1, 1, 1, 1, -1, 1, 1, 1, -1, 1, 1, -1, 1, 1, -1, -1, 1, 1, 1, -1, -1, -1, 1, -1, 1, 1, 1, -1, 1, -1, 1, -1, 1, 1, 1, -1, 1, -1, 1, -1, 1, 1, 1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 1, -1, 1, -1, -1, -1, 1, -1, 1, -1, 1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1 };

    // Dataset M-ASPCF-1: logR 0 -> 0.6 and BAF balanced -> imbalanced (0.5 +/- 0.25) at locus 41.
    internal static AlleleSpecificLocusItem[] StepTrack()
    {
        var loci = new AlleleSpecificLocusItem[80];
        for (int i = 0; i < 80; i++)
        {
            double r = Math.Round(LogRNoise[i] + (i >= 40 ? 0.6 : 0.0), 4);
            double b = Math.Round(0.5 + (i >= 40 ? BafSign[i] * 0.25 : 0.0) + BafNoise[i], 4);
            loci[i] = new AlleleSpecificLocusItem("1", (i + 1) * 1000L, r, b);
        }

        return loci;
    }
}
