// NEO-TCR-001 — TCR-recognition features of a peptide-MHC class I complex (Calis 2013 immunogenicity score)
// Evidence: docs/Evidence/NEO-TCR-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-TCR-001.md
// Source: Calis JJA et al. (2013). Properties of MHC class I presented peptides that enhance immunogenicity.
//                 PLoS Comput Biol 9(10):e1003266. https://doi.org/10.1371/journal.pcbi.1003266 (Table 2, Suppl. Table S1, formula 1)
//         IEDB Class I Immunogenicity tool 3.0 (reference implementation, run unmodified as the oracle):
//                 https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz
//         Oracle corpus: TestData/IedbImmunogenicity/calis_class_i_v3_0.jsonl.gz (tools/review/oracles/B31/neo_tcr_oracle.py)
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.Oncology;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class TcrPmhcRecognition_Tests
{
    private const string Corpus = "calis_class_i_v3_0.jsonl";
    private const double PrintedTolerance = 6e-6; // the tool prints 5 decimals (rounding error <= 5e-6)

    // Independent copy of Calis 2013 Suppl. Table S1 (left): log enrichment E; the tool's immunoscale is identical.
    private static readonly Dictionary<char, double> PaperE = new()
    {
        ['A'] = 0.127, ['C'] = -0.175, ['D'] = 0.072, ['E'] = 0.325, ['F'] = 0.380, ['G'] = 0.110, ['H'] = 0.105,
        ['I'] = 0.432, ['K'] = -0.700, ['L'] = -0.036, ['M'] = -0.570, ['N'] = -0.021, ['P'] = -0.036, ['Q'] = -0.376,
        ['R'] = 0.168, ['S'] = -0.537, ['T'] = 0.126, ['V'] = 0.134, ['W'] = 0.719, ['Y'] = -0.012,
    };

    // Calis 2013 Table 2 / Suppl. Table S1 (right), NA = 0.
    private static readonly double[] PaperI = { 0.00, 0.00, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18, 0.00 };

    // The 45 allele masks printed by predict_immunogenicity.py --allele_list (IEDB tool 3.0).
    private static readonly Dictionary<string, int[]> ToolAlleleMasks = new()
    {
        ["H-2-Db"] = new[] { 2, 5, 9 }, ["H-2-Dd"] = new[] { 2, 3, 5 }, ["H-2-Kb"] = new[] { 2, 3, 9 },
        ["H-2-Kd"] = new[] { 2, 5, 9 }, ["H-2-Kk"] = new[] { 2, 8, 9 }, ["H-2-Ld"] = new[] { 2, 5, 9 },
        ["HLA-A0101"] = new[] { 2, 3, 9 }, ["HLA-A0201"] = new[] { 1, 2, 9 }, ["HLA-A0202"] = new[] { 1, 2, 9 },
        ["HLA-A0203"] = new[] { 1, 2, 9 }, ["HLA-A0206"] = new[] { 1, 2, 9 }, ["HLA-A0211"] = new[] { 1, 2, 9 },
        ["HLA-A0301"] = new[] { 1, 2, 9 }, ["HLA-A1101"] = new[] { 1, 2, 9 }, ["HLA-A2301"] = new[] { 2, 7, 9 },
        ["HLA-A2402"] = new[] { 2, 7, 9 }, ["HLA-A2601"] = new[] { 1, 2, 9 }, ["HLA-A2902"] = new[] { 2, 7, 9 },
        ["HLA-A3001"] = new[] { 1, 3, 9 }, ["HLA-A3002"] = new[] { 2, 7, 9 }, ["HLA-A3101"] = new[] { 1, 2, 9 },
        ["HLA-A3201"] = new[] { 1, 2, 9 }, ["HLA-A3301"] = new[] { 1, 2, 9 }, ["HLA-A6801"] = new[] { 1, 2, 9 },
        ["HLA-A6802"] = new[] { 1, 2, 9 }, ["HLA-A6901"] = new[] { 1, 2, 9 }, ["HLA-B0702"] = new[] { 1, 2, 9 },
        ["HLA-B0801"] = new[] { 2, 5, 9 }, ["HLA-B1501"] = new[] { 1, 2, 9 }, ["HLA-B1502"] = new[] { 1, 2, 9 },
        ["HLA-B1801"] = new[] { 1, 2, 9 }, ["HLA-B2705"] = new[] { 2, 3, 9 }, ["HLA-B3501"] = new[] { 1, 2, 9 },
        ["HLA-B3901"] = new[] { 1, 2, 9 }, ["HLA-B4001"] = new[] { 1, 2, 9 }, ["HLA-B4002"] = new[] { 1, 2, 9 },
        ["HLA-B4402"] = new[] { 2, 3, 9 }, ["HLA-B4403"] = new[] { 2, 3, 9 }, ["HLA-B4501"] = new[] { 1, 2, 9 },
        ["HLA-B4601"] = new[] { 1, 2, 9 }, ["HLA-B5101"] = new[] { 1, 2, 9 }, ["HLA-B5301"] = new[] { 1, 2, 9 },
        ["HLA-B5401"] = new[] { 1, 2, 9 }, ["HLA-B5701"] = new[] { 1, 2, 9 }, ["HLA-B5801"] = new[] { 1, 2, 9 },
    };

    /// <summary>Formula (1) of Calis 2013 with the IEDB tool's length rule, evaluated independently of the library.</summary>
    private static double ReferenceScore(string peptide, IEnumerable<int>? masked1Based = null)
    {
        string p = peptide.ToUpperInvariant();
        int n = p.Length;
        var weights = new List<double>();
        if (n > 9)
        {
            weights.AddRange(PaperI.Take(5));
            for (int i = 0; i < n - 9; i++) weights.Add(0.30);
            weights.AddRange(PaperI.Skip(5));
        }
        else
        {
            weights.AddRange(PaperI.Take(n));
        }
        var mask = new HashSet<int>(masked1Based ?? new[] { 1, 2, n });
        double s = 0;
        for (int i = 0; i < n; i++)
            if (!mask.Contains(i + 1)) s += weights[i] * PaperE[p[i]];
        return s;
    }

    private static string CustomMaskArg(string mask) => mask;
    private static int[] ParseMask(string mask) => mask.Split(',').Select(int.Parse).ToArray();

    #region Constants (Calis 2013 Table 2 / Suppl. Table S1)

    // M2 — the 20 log-enrichment scores equal Suppl. Table S1 (and the tool's immunoscale).
    [Test]
    public void LogEnrichmentScores_EqualSupplementalTableS1()
    {
        Assert.That(TcrRecognition.LogEnrichmentScores, Has.Count.EqualTo(20), "20 amino acids (Calis 2013 Suppl. Table S1)");
        foreach (var (aa, e) in PaperE)
            Assert.That(TcrRecognition.LogEnrichmentScores[aa], Is.EqualTo(e).Within(0.0),
                $"E[{aa}] = {e} (Calis 2013 Suppl. Table S1; IEDB tool immunoscale)");
    }

    // M3 — position importance of a 9-mer: P3 .10, P4 .31, P5 .30, P6 .29, P7 .26, P8 .18, NA (P1, P2, P9) = 0.
    [Test]
    public void NineMerPositionImportance_EqualsTable2()
    {
        Assert.That(TcrRecognition.NineMerPositionImportance, Is.EqualTo(PaperI),
            "Calis 2013 Table 2 / Suppl. Table S1 (right): {NA,NA,.10,.31,.30,.29,.26,.18,NA}, NA = 0");
    }

    // M4 — per-length importance vector (Evidence "Per-length TCR-contact position table"; IEDB tool length rule).
    [TestCase(8, new[] { 0.0, 0.0, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18 })]
    [TestCase(9, new[] { 0.0, 0.0, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18, 0.0 })]
    [TestCase(10, new[] { 0.0, 0.0, 0.10, 0.31, 0.30, 0.30, 0.29, 0.26, 0.18, 0.0 })]
    [TestCase(11, new[] { 0.0, 0.0, 0.10, 0.31, 0.30, 0.30, 0.30, 0.29, 0.26, 0.18, 0.0 })]
    [TestCase(12, new[] { 0.0, 0.0, 0.10, 0.31, 0.30, 0.30, 0.30, 0.30, 0.29, 0.26, 0.18, 0.0 })]
    public void GetPositionImportance_MatchesPerLengthTable(int length, double[] expected)
    {
        Assert.That(TcrRecognition.GetPositionImportance(length), Is.EqualTo(expected),
            $"IEDB tool 3.0 length rule, L={length} (Evidence per-length table)");
    }

    // INV-5 — for L >= 9 the weight vector has L entries and is 0 at P1, P2 and the C-terminus.
    [Test]
    public void GetPositionImportance_L9to14_LengthAndZeroAnchors()
    {
        for (int l = 9; l <= 14; l++)
        {
            var w = TcrRecognition.GetPositionImportance(l);
            Assert.That(w, Has.Count.EqualTo(l), $"importance vector has L={l} entries");
            Assert.That(new[] { w[0], w[1], w[l - 1] }, Is.All.EqualTo(0.0), $"P1, P2, P{l} weight 0 (tool length rule)");
            Assert.That(w[2], Is.EqualTo(0.10));
            Assert.That(w[3], Is.EqualTo(0.31));
            Assert.That(w[l - 2], Is.EqualTo(0.18), "P(L-1) = .18");
        }
    }

    // M5 — default anchors P1, P2, C-terminus.
    [Test]
    public void GetDefaultAnchorPositions_1_2_L()
    {
        for (int l = 8; l <= 14; l++)
            Assert.That(TcrRecognition.GetDefaultAnchorPositions(l), Is.EqualTo(new[] { 1, 2, l }),
                $"IEDB tool 3.0 default mask [1, 2, 'cterm'], L={l}");
    }

    #endregion

    #region Allele table

    // M9 / INV-8 — 45 allele masks equal to the tool's.
    [Test]
    public void AlleleAnchorPositions_Has45ToolEntries()
    {
        Assert.That(TcrRecognition.AlleleAnchorPositions, Has.Count.EqualTo(45), "IEDB tool 3.0 --allele_list has 45 alleles");
        foreach (var (allele, mask) in ToolAlleleMasks)
        {
            Assert.That(TcrRecognition.AlleleAnchorPositions.ContainsKey(allele), Is.True, $"{allele} present in the tool");
            Assert.That(TcrRecognition.AlleleAnchorPositions[allele], Is.EqualTo(mask), $"{allele} mask (IEDB tool 3.0 source)");
            Assert.That(mask, Is.All.InRange(1, 9), "INV-8: each position in [1, 9]");
        }
    }

    // M9 — lookup normalisation ('*' and ':' stripped) and unknown allele.
    [Test]
    public void TryGetAlleleAnchorPositions_StripsStarAndColon_UnknownFalse()
    {
        Assert.That(TcrRecognition.TryGetAlleleAnchorPositions("HLA-A*02:01", out var mask), Is.True,
            "tool strips '*' and ':' -> HLA-A0201");
        Assert.That(mask, Is.EqualTo(new[] { 1, 2, 9 }));
        Assert.That(TcrRecognition.TryGetAlleleAnchorPositions("HLA-B0801", out var b0801), Is.True);
        Assert.That(b0801, Is.EqualTo(new[] { 2, 5, 9 }), "HLA-B0801 anchors P2, P5, P9 (Calis 2013 Results)");
        Assert.That(TcrRecognition.TryGetAlleleAnchorPositions("HLA-A9999", out _), Is.False, "unknown allele (oracle error row)");
    }

    // S7 — case-sensitive key; ':' stripped before the lookup.
    [Test]
    public void TryGetAlleleAnchorPositions_CaseSensitive()
    {
        Assert.That(TcrRecognition.TryGetAlleleAnchorPositions("hla-a0201", out _), Is.False, "tool lookup is case-sensitive");
        Assert.That(TcrRecognition.TryGetAlleleAnchorPositions("HLA-A02:01", out _), Is.True, "':' stripped -> HLA-A0201");
    }

    #endregion

    #region CalculateImmunogenicityScore

    // M1 — Calis 2013 Suppl. Table S1 worked example, SLFNTVATL, HLA-A*0201 masks 1, 2, 9: paper 0.164, tool 0.16385.
    [Test]
    public void CalculateImmunogenicityScore_PaperWorkedExample()
    {
        double byMask = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", new[] { 1, 2, 9 });
        double byAllele = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", "HLA-A*02:01");
        double byDefault = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL");

        foreach (double s in new[] { byMask, byAllele, byDefault })
        {
            Assert.That(s, Is.EqualTo(0.16385).Within(PrintedTolerance), "IEDB tool 3.0 prints 0.16385");
            Assert.That(s, Is.EqualTo(0.164).Within(5e-4), "Calis 2013 Suppl. Table S1 prints S = 0.164");
        }
    }

    // M10 — hand computations (Evidence table): unrounded sums of E x I.
    [Test]
    public void CalculateImmunogenicityScore_TenMer_HandValue()
    {
        // weights 0,0,.10,.31,.30,.30,.29,.26,.18,0 ; P3..P9 = W,S,N,F,D,Y,L
        double hand = 0.719 * 0.10 + -0.537 * 0.31 + -0.021 * 0.30 + 0.380 * 0.30 + 0.072 * 0.29 + -0.012 * 0.26 + -0.036 * 0.18;
        double s = TcrRecognition.CalculateImmunogenicityScore("ERWSNFDYLG");

        Assert.That(s, Is.EqualTo(hand).Within(1e-9), "hand computation of formula (1), 10-mer length rule");
        Assert.That(s, Is.EqualTo(0.02441).Within(PrintedTolerance), "tool prints 0.02441 (Evidence hand table)");
    }

    // M10 — 8-mer: P8 is the C-terminus (masked), weights N-terminus aligned.
    [Test]
    public void CalculateImmunogenicityScore_EightMer_HandValue()
    {
        // P3..P7 = E,P,F,C,F with weights .10,.31,.30,.29,.26
        double hand = 0.325 * 0.10 + -0.036 * 0.31 + 0.380 * 0.30 + -0.175 * 0.29 + 0.380 * 0.26;
        double s = TcrRecognition.CalculateImmunogenicityScore("ASEPFCFE");

        Assert.That(s, Is.EqualTo(hand).Within(1e-9), "hand computation, 8-mer (first 8 weights)");
        Assert.That(s, Is.EqualTo(0.18339).Within(PrintedTolerance), "tool prints 0.18339");
    }

    // M10 / S4 — all-W and all-K 9-mers: E x sum(I) = E x 1.44.
    [Test]
    public void CalculateImmunogenicityScore_AllW_AllK()
    {
        double w = TcrRecognition.CalculateImmunogenicityScore("WWWWWWWWW");
        double k = TcrRecognition.CalculateImmunogenicityScore("KKKKKKKKK");

        Assert.That(w, Is.EqualTo(0.719 * 1.44).Within(1e-9), "0.719 x (0.10+0.31+0.30+0.29+0.26+0.18) = 1.03536");
        Assert.That(w, Is.EqualTo(1.03536).Within(1e-9));
        Assert.That(k, Is.EqualTo(-1.008).Within(1e-9), "-0.700 x 1.44");
        Assert.That(w - k, Is.EqualTo((0.719 + 0.700) * 1.44).Within(1e-9), "S4 difference");
        Assert.That(w, Is.GreaterThan(0).And.GreaterThan(k), "S4 sign: positive = more like immunogenic peptides");
    }

    // S3 — 8-mer: P8 weight .18 unused by default (P8 = C-terminus), used with custom mask {1,2}.
    [Test]
    public void CalculateImmunogenicityScore_EightMer_CustomMaskUsesP8()
    {
        double hand = 0.18339 + 0.325 * 0.18; // default value + P8 E x .18
        double s = TcrRecognition.CalculateImmunogenicityScore("ASEPFCFE", new[] { 1, 2 });

        Assert.That(s, Is.EqualTo(hand).Within(PrintedTolerance), "Evidence corner case 7: P8 weight 0.18 used when P8 not masked");
    }

    // S2 — HLA-A0101 {2,3,9} on a 10-mer masks the absolute P9, not the C-terminus P10 (tool convention, Evidence corner case 6).
    [Test]
    public void CalculateImmunogenicityScore_AlleleMaskOnTenMer_MasksAbsoluteP9()
    {
        // contributions left: P4..P8 of ERWSNFDYLG with weights .31,.30,.30,.29,.26
        double hand = -0.537 * 0.31 + -0.021 * 0.30 + 0.380 * 0.30 + 0.072 * 0.29 + -0.012 * 0.26;
        double s = TcrRecognition.CalculateImmunogenicityScore("ERWSNFDYLG", "HLA-A0101");

        Assert.That(s, Is.EqualTo(hand).Within(1e-9), "absolute-position mask {2,3,9}; P10 weight 0 anyway (-0.04101)");
    }

    // S1 — a custom mask replaces the default mask completely and differs from the allele mask; the allele overload takes only the allele mask.
    [Test]
    public void CalculateImmunogenicityScore_CustomMaskDiffersFromAlleleMask()
    {
        double custom = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", new[] { 4, 5, 6 });
        double allele = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", "HLA-A0201");

        Assert.That(custom, Is.EqualTo(0.10 * 0.380 + 0.26 * 0.127 + 0.18 * 0.126).Within(1e-9),
            "mask {4,5,6} leaves P3, P7, P8 (P1, P2, P9 weight 0): 0.038 + 0.03302 + 0.02268");
        Assert.That(custom, Is.Not.EqualTo(allele).Within(1e-3), "custom {4,5,6} vs allele A0201 {1,2,9}");
    }

    // INV-6 — lower case accepted as in the tool (oracle row 'slfntvatl').
    [Test]
    public void CalculateImmunogenicityScore_LowerCase_EqualsUpperCase()
    {
        Assert.That(TcrRecognition.CalculateImmunogenicityScore("slfntvatl"),
            Is.EqualTo(TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL")).Within(0.0),
            "tool upper-cases the input");
    }

    #endregion

    #region Oracle corpus (IEDB Immunogenicity 3.0)

    private static List<JsonElement> Rows(string kind, string? mode = null) =>
        OracleData.ReadRows(Corpus)
            .Where(r => r.GetProperty("kind").GetString() == kind &&
                        (mode == null || r.GetProperty("mode").GetString() == mode))
            .ToList();

    // Corpus integrity (Evidence "Content": 207 default, 192 custom-mask, 361 allele, 4 error rows).
    [Test]
    public void OracleCorpus_HasDocumentedRowCounts()
    {
        Assert.That(Rows("score", "default"), Has.Count.EqualTo(207), "Evidence: 207 default rows");
        Assert.That(Rows("score", "custom_mask"), Has.Count.EqualTo(192), "Evidence: 192 custom-mask rows");
        Assert.That(Rows("score", "allele"), Has.Count.EqualTo(361), "Evidence: 361 allele rows");
        Assert.That(Rows("error"), Has.Count.EqualTo(4), "Evidence: 4 error rows");
    }

    // M6 — every default-mode row of length 8..14 (+ lower-case row); length 15 is outside the library window.
    [Test]
    public void CalculateImmunogenicityScore_DefaultOracleRows_Match()
    {
        int checkedRows = 0;
        foreach (var r in Rows("score", "default"))
        {
            string pep = r.GetProperty("peptide").GetString()!;
            double expected = r.GetProperty("score").GetDouble();
            if (pep.Length > TcrRecognition.MaxPeptideLength)
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => TcrRecognition.CalculateImmunogenicityScore(pep),
                    $"{pep}: length {pep.Length} outside the 8-14 window (ASSUMPTION 1)");
                continue;
            }
            Assert.That(TcrRecognition.CalculateImmunogenicityScore(pep), Is.EqualTo(expected).Within(PrintedTolerance),
                $"default mask {pep} (IEDB tool 3.0 output {expected})");
            checkedRows++;
        }
        Assert.That(checkedRows, Is.GreaterThanOrEqualTo(180), "M6: about 182 rows of length 8-14 + 6 published");
    }

    // M7 — every custom-mask row.
    [Test]
    public void CalculateImmunogenicityScore_CustomMaskOracleRows_Match()
    {
        int n = 0;
        foreach (var r in Rows("score", "custom_mask"))
        {
            string pep = r.GetProperty("peptide").GetString()!;
            string mask = r.GetProperty("custom_mask").GetString()!;
            double expected = r.GetProperty("score").GetDouble();

            Assert.That(TcrRecognition.CalculateImmunogenicityScore(pep, ParseMask(CustomMaskArg(mask))),
                Is.EqualTo(expected).Within(PrintedTolerance), $"custom mask {mask} {pep} (IEDB tool 3.0 output {expected})");
            n++;
        }
        Assert.That(n, Is.EqualTo(192), "M7: 192 rows");
    }

    // M8 — every allele-mask row via the allele overload.
    [Test]
    public void CalculateImmunogenicityScore_AlleleOracleRows_Match()
    {
        int n = 0;
        foreach (var r in Rows("score", "allele"))
        {
            string pep = r.GetProperty("peptide").GetString()!;
            string allele = r.GetProperty("allele").GetString()!;
            double expected = r.GetProperty("score").GetDouble();

            Assert.That(TcrRecognition.CalculateImmunogenicityScore(pep, allele),
                Is.EqualTo(expected).Within(PrintedTolerance), $"allele {allele} {pep} (IEDB tool 3.0 output {expected})");
            n++;
        }
        Assert.That(n, Is.EqualTo(361), "M8: 361 rows");
    }

    // C4 — each oracle error row (tool exit code 1) is rejected by the library.
    [Test]
    public void OracleErrorRows_AreRejected()
    {
        foreach (var r in Rows("error"))
        {
            string pep = r.GetProperty("peptide").GetString()!;
            var args = r.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToArray();
            string label = $"{r.GetProperty("case").GetString()} (tool exit {r.GetProperty("returncode").GetInt32()})";

            if (args.Length == 0)
                Assert.Throws<ArgumentException>(() => TcrRecognition.CalculateImmunogenicityScore(pep), label);
            else if (args[0].StartsWith("--custom_mask=", StringComparison.Ordinal))
            {
                int[] mask = ParseMask(args[0]["--custom_mask=".Length..]);
                Assert.Throws<ArgumentOutOfRangeException>(() => TcrRecognition.CalculateImmunogenicityScore(pep, mask), label);
            }
            else if (args[0].StartsWith("--allele=", StringComparison.Ordinal))
            {
                string allele = args[0]["--allele=".Length..];
                Assert.Throws<ArgumentException>(() => TcrRecognition.CalculateImmunogenicityScore(pep, allele), label);
            }
            else Assert.Fail("unknown oracle error row " + label);
        }
    }

    #endregion

    #region Input contract

    // M11 — input contract (Evidence: oracle error rows, tool point 7; Spec section 2).
    [Test]
    public void CalculateImmunogenicityScore_InputContract()
    {
        Assert.Throws<ArgumentNullException>(() => TcrRecognition.CalculateImmunogenicityScore((string)null!), "null peptide");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore(""), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty peptide");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVXTL"), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "X is not one of ACDEFGHIKLMNPQRSTVWY");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVBTL"), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "B invalid (oracle error row)");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVA"), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "7-mer below 8");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATLSLFNTVA"), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "16-mer above 14");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATLSLFNTV"), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "15-mer above 14");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", new[] { 10 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "mask index > length (tool exit 1)");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", new[] { 0 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "1-based positions");
        Assert.That(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", "HLA-A9999"), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "unknown allele (tool exit 1)");
        Assert.Throws<ArgumentNullException>(() => TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", (string)null!), "null allele");
        Assert.Throws<ArgumentOutOfRangeException>(() => TcrRecognition.GetPositionImportance(7));
        Assert.Throws<ArgumentOutOfRangeException>(() => TcrRecognition.GetPositionImportance(15));
        Assert.Throws<ArgumentOutOfRangeException>(() => TcrRecognition.GetDefaultAnchorPositions(7));
    }

    // S6 — the published collections cannot be mutated by callers.
    [Test]
    public void PublicCollections_AreReadOnly()
    {
        Assert.That(TcrRecognition.GetPositionImportance(9), Is.Not.InstanceOf<double[]>());
        Assert.That((TcrRecognition.GetPositionImportance(9) as IList<double>)?.IsReadOnly ?? true, Is.True);
        Assert.That(TcrRecognition.NineMerPositionImportance, Is.Not.InstanceOf<double[]>());
        Assert.That((TcrRecognition.NineMerPositionImportance as IList<double>)?.IsReadOnly ?? true, Is.True);
        Assert.That((TcrRecognition.LogEnrichmentScores as IDictionary<char, double>)?.IsReadOnly ?? true, Is.True);
        Assert.That((TcrRecognition.AlleleAnchorPositions as IDictionary<string, IReadOnlyList<int>>)?.IsReadOnly ?? true, Is.True);
        Assert.That((TcrRecognition.GetDefaultAnchorPositions(9) as IList<int>)?.IsReadOnly ?? true, Is.True);
        Assert.That(TcrRecognition.AlleleAnchorPositions["HLA-A0201"], Is.Not.InstanceOf<int[]>());
    }

    #endregion

    #region GetPositionContributions

    // M13 — Suppl. Table S1 worked example, itemised.
    [Test]
    public void GetPositionContributions_PaperWorkedExample()
    {
        var rows = TcrRecognition.GetPositionContributions("SLFNTVATL", new[] { 1, 2, 9 });
        double[] expected = { 0, 0, 0.0380, -0.00651, 0.0378, 0.03886, 0.03302, 0.02268, 0 };

        Assert.That(rows, Has.Count.EqualTo(9));
        for (int i = 0; i < 9; i++)
        {
            Assert.That(rows[i].Position, Is.EqualTo(i + 1), "1-based positions");
            Assert.That(rows[i].Residue, Is.EqualTo("SLFNTVATL"[i]));
            Assert.That(rows[i].Contribution, Is.EqualTo(expected[i]).Within(1e-9), $"P{i + 1} contribution (Suppl. Table S1 worked example)");
            Assert.That(rows[i].IsMasked, Is.EqualTo(i is 0 or 1 or 8), $"P{i + 1} masked iff in {{1,2,9}}");
        }
        Assert.That(rows[3].Importance, Is.EqualTo(0.31));
        Assert.That(rows[3].LogEnrichment, Is.EqualTo(-0.021));
        Assert.That(rows.Sum(r => r.Contribution), Is.EqualTo(0.16385).Within(PrintedTolerance), "sum = 0.16385");
    }

    // INV-3 — sum of the contributions equals the score for the same mask (default and custom).
    [Test]
    public void GetPositionContributions_SumEqualsScore()
    {
        foreach (string pep in new[] { "ASEPFCFE", "SLFNTVATL", "ERWSNFDYLG", "ERWSNFDYLGAK" })
        {
            Assert.That(TcrRecognition.GetPositionContributions(pep).Sum(r => r.Contribution),
                Is.EqualTo(TcrRecognition.CalculateImmunogenicityScore(pep)).Within(1e-12), $"INV-3 default mask {pep}");
            Assert.That(TcrRecognition.GetPositionContributions(pep, new[] { 4, 5 }).Sum(r => r.Contribution),
                Is.EqualTo(TcrRecognition.CalculateImmunogenicityScore(pep, new[] { 4, 5 })).Within(1e-12), $"INV-3 custom mask {pep}");
        }
    }

    #endregion

    #region AnalyzeSubstitution

    // M12 — mutation at a masked position: no effect, not a scored position.
    [Test]
    public void AnalyzeSubstitution_MaskedPosition_DeltaZero()
    {
        var a = TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFNTVATK", new[] { 1, 2, 9 });

        Assert.That(a.Substitutions, Has.Count.EqualTo(1));
        Assert.That(a.Substitutions[0].Position, Is.EqualTo(9));
        Assert.That(a.Substitutions[0].WildTypeResidue, Is.EqualTo('L'));
        Assert.That(a.Substitutions[0].MutantResidue, Is.EqualTo('K'));
        Assert.That(a.Substitutions[0].IsScoredPosition, Is.False, "P9 masked: M(H,p) = 0 (formula 1)");
        Assert.That(a.Substitutions[0].ScoreDelta, Is.EqualTo(0.0));
        Assert.That(a.DeltaScore, Is.EqualTo(0.0).Within(1e-12), "INV-1");
    }

    // M12 — P4 N->A: 0.31 x (0.127 - (-0.021)) = 0.04588.
    [Test]
    public void AnalyzeSubstitution_P4_NtoA_Delta()
    {
        foreach (var a in new[]
        {
            TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFATVATL", new[] { 1, 2, 9 }),
            TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFATVATL", "HLA-A*02:01"),
        })
        {
            Assert.That(a.Substitutions, Has.Count.EqualTo(1));
            var s = a.Substitutions[0];
            Assert.That(s.Position, Is.EqualTo(4));
            Assert.That(s.Importance, Is.EqualTo(0.31));
            Assert.That(s.IsScoredPosition, Is.True);
            Assert.That(s.ScoreDelta, Is.EqualTo(0.31 * (0.127 - -0.021)).Within(1e-12), "0.31 x 0.148 = 0.04588");
            Assert.That(a.DeltaScore, Is.EqualTo(0.04588).Within(1e-9));
            Assert.That(a.MutantScore - a.WildTypeScore, Is.EqualTo(a.DeltaScore).Within(1e-12), "INV-4");
            Assert.That(a.WildTypeScore, Is.EqualTo(0.16385).Within(PrintedTolerance));
        }
    }

    // M12 — different lengths are rejected; identical peptides have no substitutions.
    [Test]
    public void AnalyzeSubstitution_UnequalLengths_Throws_Identical_NoSubstitutions()
    {
        Assert.That(() => TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFNTVATLK"), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "unequal lengths");
        var same = TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFNTVATL");
        Assert.That(same.Substitutions, Is.Empty);
        Assert.That(same.DeltaScore, Is.EqualTo(0.0));
    }

    // INV-4 — DeltaScore is the sum of the per-position ScoreDelta.
    [Test]
    public void AnalyzeSubstitution_MultipleSubstitutions_DeltaIsSumOfPositions()
    {
        var a = TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SKFATWATI");

        Assert.That(a.Substitutions.Select(s => s.Position), Is.EqualTo(new[] { 2, 4, 6, 9 }));
        Assert.That(a.Substitutions.Sum(s => s.ScoreDelta), Is.EqualTo(a.DeltaScore).Within(1e-12), "INV-4");
        Assert.That(a.DeltaScore, Is.EqualTo(ReferenceScore("SKFATWATI") - ReferenceScore("SLFNTVATL")).Within(1e-12));
        Assert.That(a.Substitutions.Where(s => s.IsScoredPosition).Select(s => s.Position), Is.EqualTo(new[] { 4, 6 }),
            "default mask {1,2,9}: P2 and P9 masked");
    }

    // S5 — the same G->W change scores in order of position importance .31 > .30 > .29 > .26 > .18 > .10.
    [Test]
    public void AnalyzeSubstitution_DeltaMagnitude_OrderedByImportance()
    {
        const string wt = "GGGGGGGGG";
        int[] order = { 4, 5, 6, 7, 8, 3 };
        double[] expectedImportance = { 0.31, 0.30, 0.29, 0.26, 0.18, 0.10 };
        double previous = double.MaxValue;
        for (int i = 0; i < order.Length; i++)
        {
            char[] m = wt.ToCharArray();
            m[order[i] - 1] = 'W';
            var a = TcrRecognition.AnalyzeSubstitution(wt, new string(m));

            Assert.That(a.DeltaScore, Is.EqualTo(expectedImportance[i] * (0.719 - 0.110)).Within(1e-12),
                $"P{order[i]}: I x (E[W] - E[G]) (Table 2)");
            Assert.That(a.DeltaScore, Is.LessThan(previous), "ordering by importance");
            previous = a.DeltaScore;
        }
    }

    #endregion

    #region Properties (seeded sweeps)

    private const string Amino = "ACDEFGHIKLMNPQRSTVWY";

    private static string RandomPeptide(Random rng, int length) =>
        new(Enumerable.Range(0, length).Select(_ => Amino[rng.Next(Amino.Length)]).ToArray());

    // C1 / INV-2 — a substitution at unmasked p changes S by I_p x (E[new] - E[old]).
    [Test]
    public void Property_SubstitutionChangesScoreByImportanceTimesDeltaE()
    {
        var rng = new Random(31);
        for (int t = 0; t < 300; t++)
        {
            int len = rng.Next(8, 15);
            string pep = RandomPeptide(rng, len);
            int pos = rng.Next(3, len); // P3..P(L-1): unmasked under the default mask
            char x = Amino[rng.Next(Amino.Length)];
            string mut = pep.Remove(pos - 1, 1).Insert(pos - 1, x.ToString());
            double importance = TcrRecognition.GetPositionImportance(len)[pos - 1];

            double diff = TcrRecognition.CalculateImmunogenicityScore(mut) - TcrRecognition.CalculateImmunogenicityScore(pep);
            Assert.That(diff, Is.EqualTo(importance * (PaperE[x] - PaperE[pep[pos - 1]])).Within(1e-12),
                $"INV-2: {pep} P{pos} -> {x}");
            Assert.That(TcrRecognition.CalculateImmunogenicityScore(pep), Is.EqualTo(ReferenceScore(pep)).Within(1e-12),
                "formula (1) with the IEDB length rule, evaluated independently");
        }
    }

    // C2 / INV-1 / INV-7 — changing P1, P2 or the C-terminus does not change the default-masked score.
    [Test]
    public void Property_DefaultMask_IgnoresP1P2AndCTerminus()
    {
        var rng = new Random(32);
        for (int t = 0; t < 300; t++)
        {
            int len = rng.Next(8, 15);
            string pep = RandomPeptide(rng, len);
            double s = TcrRecognition.CalculateImmunogenicityScore(pep);
            foreach (int pos in new[] { 1, 2, len })
            {
                char[] c = pep.ToCharArray();
                c[pos - 1] = Amino[rng.Next(Amino.Length)];
                Assert.That(TcrRecognition.CalculateImmunogenicityScore(new string(c)), Is.EqualTo(s).Within(1e-12),
                    $"INV-1/7: {pep} masked P{pos} changed");
            }
        }
    }

    // C3 / INV-9 — pure function: results do not depend on call order.
    [Test]
    public void Property_OrderIndependent()
    {
        string[] peps = { "SLFNTVATL", "ERWSNFDYLG", "ASEPFCFE", "WWWWWWWWW", "KKKKKKKKK" };
        double[] forward = peps.Select(p => TcrRecognition.CalculateImmunogenicityScore(p)).ToArray();
        double[] backward = peps.Reverse().Select(p => TcrRecognition.CalculateImmunogenicityScore(p)).Reverse().ToArray();

        Assert.That(backward, Is.EqualTo(forward), "INV-9");
    }

    #endregion
}
