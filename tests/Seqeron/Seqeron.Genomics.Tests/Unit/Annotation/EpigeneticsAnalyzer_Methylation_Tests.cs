// EPIGEN-METHYL-001 — Methylation Analysis (context classification + profile)
// Evidence: docs/Evidence/EPIGEN-METHYL-001-Evidence.md
// TestSpec: tests/TestSpecs/EPIGEN-METHYL-001.md
// Source: Cornish-Bowden (1985) Nucl. Acids Res. 13:3021–3030 (IUPAC H = A,C,T);
//         Krueger & Andrews (2011) Bioinformatics 27(11):1571–1572 (Bismark contexts);
//         Lister et al. (2009) Nature 462:315–322; Schultz et al. (2012) Trends Genet. 28:583–585.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using MethylationType = EpigeneticsAnalyzer.MethylationType;
using MethylationSite = EpigeneticsAnalyzer.MethylationSite;

[TestFixture]
public class EpigeneticsAnalyzer_Methylation_Tests
{
    #region GetMethylationContext

    // M1 — CpG: C immediately followed by G (Bismark; Lister 2009)
    [Test]
    public void GetMethylationContext_CpG_ReturnsCpG()
    {
        // A C G T : C at index 1, next base G → CpG
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("ACGT", 1);

        Assert.That(ctx, Is.EqualTo(MethylationType.CpG),
            "C followed by G is CpG per Bismark/Lister context definition");
    }

    // M2 — CHG: C, H(=A), G (H ∈ {A,C,T} per IUPAC)
    [Test]
    public void GetMethylationContext_CHG_ReturnsCHG()
    {
        // C A G : C at 0, H=A, then G → CHG
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CAG", 0);

        Assert.That(ctx, Is.EqualTo(MethylationType.CHG),
            "C,H,G is CHG (H=A is a valid IUPAC H)");
    }

    // M3 — CHH: C, H(=A), H(=A)
    [Test]
    public void GetMethylationContext_CHH_ReturnsCHH()
    {
        // C A A : C at 0, H=A, H=A → CHH
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CAA", 0);

        Assert.That(ctx, Is.EqualTo(MethylationType.CHH),
            "C,H,H is CHH (both H positions are A)");
    }

    // M4 — H excludes G: C followed by G is CpG, never CHG
    [Test]
    public void GetMethylationContext_NextBaseG_IsCpGNotCHG()
    {
        // C G G : next base is G → CpG (the G is not an H)
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CGG", 0);

        Assert.That(ctx, Is.EqualTo(MethylationType.CpG),
            "Next base G makes this CpG; G is excluded from IUPAC H (Cornish-Bowden 1985)");
    }

    // M5 — CHG with H=C
    [Test]
    public void GetMethylationContext_CHGWithHC_ReturnsCHG()
    {
        // C C G : H=C, then G → CHG
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CCG", 0);

        Assert.That(ctx, Is.EqualTo(MethylationType.CHG),
            "C,H=C,G is CHG (C is a valid IUPAC H)");
    }

    // M6 — CHG with H=T
    [Test]
    public void GetMethylationContext_CHGWithHT_ReturnsCHG()
    {
        // C T G : H=T, then G → CHG
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CTG", 0);

        Assert.That(ctx, Is.EqualTo(MethylationType.CHG),
            "C,H=T,G is CHG (T is a valid IUPAC H)");
    }

    // M7 — Index not a cytosine → no context
    [Test]
    public void GetMethylationContext_NonCytosine_ReturnsNull()
    {
        // A at index 0 has no methylation context
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("ACGT", 0);

        Assert.That(ctx, Is.Null, "Only cytosines have a methylation context");
    }

    // M8 — Incomplete downstream context (non-CpG needs a third base)
    [Test]
    public void GetMethylationContext_IncompleteContext_ReturnsNull()
    {
        // C A : C at 0, next is H but no third base → cannot decide CHG vs CHH
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CA", 0);

        Assert.That(ctx, Is.Null,
            "CHG/CHH need a third base; a truncated window is unclassified");
    }

    // M9 — Terminal CG is still an unambiguous CpG (only two bases needed)
    [Test]
    public void GetMethylationContext_TerminalCG_ReturnsCpG()
    {
        // A A C G : C at index 2, next G at the very end → CpG
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("AACG", 2);

        Assert.That(ctx, Is.EqualTo(MethylationType.CpG),
            "Terminal CG is CpG; CpG needs only the two bases C and G");
    }

    // S1 — Case-insensitive classification (INV-06)
    [Test]
    public void GetMethylationContext_Lowercase_ReturnsCpG()
    {
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("acgt", 1);

        Assert.That(ctx, Is.EqualTo(MethylationType.CpG),
            "Classification is case-insensitive (lowercase acgt → CpG at 1)");
    }

    // C1 — Non-ACGT base in context → undetermined
    [Test]
    public void GetMethylationContext_NonAcgtBase_ReturnsNull()
    {
        // C N G : N is not in {A,C,T}, so the H position is invalid → unclassified
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CNG", 0);

        Assert.That(ctx, Is.Null,
            "A non-ACGT base in the H position leaves the context undetermined");
    }

    // C1b — Non-ACGT base in the THIRD (second H) position → undetermined.
    // C A N : C, H=A (valid), then N ∉ {A,C,G,T}; not G (so not CHG) and not H
    // (so not CHH) → unclassified. Covers the CHH invalid-third-base branch.
    // Evidence: non-ACGT bases in context positions give an undetermined context
    // (Cornish-Bowden 1985 H = A/C/T; Bismark context geometry).
    [Test]
    public void GetMethylationContext_NonAcgtThirdBase_ReturnsNull()
    {
        var ctx = EpigeneticsAnalyzer.GetMethylationContext("CAN", 0);

        Assert.That(ctx, Is.Null,
            "A non-ACGT base in the third context position leaves CHG/CHH undetermined");
    }

    // C2 — Index out of range → null
    [Test]
    public void GetMethylationContext_IndexOutOfRange_ReturnsNull()
    {
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("ACGT", 10), Is.Null,
                "Index beyond length returns null");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("ACGT", -1), Is.Null,
                "Negative index returns null");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext(null!, 0), Is.Null,
                "Null sequence returns null");
        });
    }

    #endregion

    #region FindMethylationSites

    // M10 — Enumerates all three contexts at exact 0-based positions
    // Evidence: CGACAGCAA → CpG@0 (CG), CHG@3 (CAG), CHH@6 (CAA)
    [Test]
    public void FindMethylationSites_AllContexts_ReturnsExactSites()
    {
        string sequence = "CGACAGCAA";
        // C G A C A G C A A
        // 0 1 2 3 4 5 6 7 8

        var sites = EpigeneticsAnalyzer.FindMethylationSites(sequence).ToList();

        var cpg = sites.Single(s => s.Type == MethylationType.CpG);
        var chg = sites.Single(s => s.Type == MethylationType.CHG);
        var chh = sites.Single(s => s.Type == MethylationType.CHH);

        Assert.Multiple(() =>
        {
            Assert.That(sites, Has.Count.EqualTo(3),
                "CGACAGCAA has exactly 3 classifiable cytosines (one per context)");
            Assert.That(cpg.Position, Is.EqualTo(0), "CpG at position 0 (CG)");
            Assert.That(chg.Position, Is.EqualTo(3), "CHG at position 3 (C,A,G)");
            Assert.That(chh.Position, Is.EqualTo(6), "CHH at position 6 (C,A,A)");
        });
    }

    // M11 — Every reported position indexes a cytosine (INV-03)
    [Test]
    public void FindMethylationSites_PositionsAreZeroBasedAtCytosine()
    {
        string sequence = "CGACAGCAA";

        var sites = EpigeneticsAnalyzer.FindMethylationSites(sequence).ToList();

        Assert.Multiple(() =>
        {
            // Guard against a vacuously-true All(...) on an empty result.
            Assert.That(sites, Is.Not.Empty, "Sequence must yield sites to test positions");
            Assert.That(sites.All(s => char.ToUpperInvariant(sequence[s.Position]) == 'C'),
                Is.True, "Every site position must index a cytosine (0-based)");
        });
    }

    // M15 — Null and empty input → empty
    [Test]
    public void FindMethylationSites_NullOrEmpty_ReturnsEmpty()
    {
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.FindMethylationSites(null!).ToList(), Is.Empty,
                "Null sequence yields no sites");
            Assert.That(EpigeneticsAnalyzer.FindMethylationSites("").ToList(), Is.Empty,
                "Empty sequence yields no sites");
        });
    }

    // S2 — Lowercase input yields the same sites (INV-06)
    [Test]
    public void FindMethylationSites_Lowercase_ReturnsSameSites()
    {
        var sites = EpigeneticsAnalyzer.FindMethylationSites("cgacagcaa").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(sites, Has.Count.EqualTo(3), "Lowercase input yields the same 3 sites");
            Assert.That(sites.Single(s => s.Type == MethylationType.CpG).Position, Is.EqualTo(0));
            Assert.That(sites.Single(s => s.Type == MethylationType.CHG).Position, Is.EqualTo(3));
            Assert.That(sites.Single(s => s.Type == MethylationType.CHH).Position, Is.EqualTo(6));
        });
    }

    #endregion

    #region GenerateMethylationProfile

    // M12 — Weighted methylation level per Schultz (2012): Σmeth/Σtotal
    // CpG sites (0.8, cov 10) and (0.2, cov 10) → (8+2)/(10+10) = 0.5
    [Test]
    public void GenerateMethylationProfile_WeightedCpGLevel_ReturnsExact()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.8, 10),
            new MethylationSite(5, MethylationType.CpG, "CG", 0.2, 10),
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.That(profile.CpGMethylation, Is.EqualTo(0.5).Within(1e-10),
            "Weighted CpG level = (0.8*10 + 0.2*10)/(10+10) = 10/20 = 0.5 (Schultz 2012)");
    }

    // S3 — Weighted level differs from unweighted mean under unequal coverage (INV-05)
    // (0.8, cov 90) and (0.2, cov 10) → (72+2)/(100) = 0.74; mean of fractions = 0.5
    [Test]
    public void GenerateMethylationProfile_UnequalCoverage_UsesWeightedLevel()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.8, 90),
            new MethylationSite(5, MethylationType.CpG, "CG", 0.2, 10),
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.That(profile.CpGMethylation, Is.EqualTo(0.74).Within(1e-10),
            "Weighted level = (0.8*90 + 0.2*10)/100 = 74/100 = 0.74, not the 0.5 unweighted mean");
    }

    // M13 — CpG counts and the 0.5 descriptive cutoff
    [Test]
    public void GenerateMethylationProfile_CpGCounts_AreExact()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.8, 10), // ≥0.5 → methylated
            new MethylationSite(5, MethylationType.CpG, "CG", 0.2, 10), // <0.5 → not
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalCpGSites, Is.EqualTo(2), "Two CpG sites present");
            Assert.That(profile.MethylatedCpGSites, Is.EqualTo(1),
                "One CpG site has level ≥ 0.5 (descriptive cutoff)");
        });
    }

    // S3b — Per-context levels are computed independently
    [Test]
    public void GenerateMethylationProfile_PerContext_AreSeparate()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.9, 10),
            new MethylationSite(3, MethylationType.CHG, "CAG", 0.5, 10),
            new MethylationSite(6, MethylationType.CHH, "CAA", 0.1, 10),
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(profile.CpGMethylation, Is.EqualTo(0.9).Within(1e-10), "CpG level = 0.9");
            Assert.That(profile.CHGMethylation, Is.EqualTo(0.5).Within(1e-10), "CHG level = 0.5");
            Assert.That(profile.CHHMethylation, Is.EqualTo(0.1).Within(1e-10), "CHH level = 0.1");
            // Global weighted level over all sites: (9+5+1)/30 = 0.5
            Assert.That(profile.GlobalMethylation, Is.EqualTo(0.5).Within(1e-10),
                "Global weighted level = (0.9+0.5+0.1)*10 / 30 = 15/30 = 0.5");
        });
    }

    // R5-A4: the CpG count of the ungated profile uses the CALLER'S level cut-off (no sourced default); levels do not depend on it.
    [Test]
    public void GenerateMethylationProfileByLevel_CountUsesTheCallersCutoff_AndRejectsInvalidCutoffs()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 1.0, 10),
            new MethylationSite(5, MethylationType.CpG, "CG", 0.5, 10),
            new MethylationSite(9, MethylationType.CpG, "CG", 0.25, 10),
            new MethylationSite(11, MethylationType.CHG, "CAG", 1.0, 10),
        };

        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.0).MethylatedCpGSites, Is.EqualTo(3));
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.25).MethylatedCpGSites, Is.EqualTo(3), ">= is inclusive");
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5).MethylatedCpGSites, Is.EqualTo(2));
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.75).MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 1.0).MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.9).CpGMethylation,
                Is.EqualTo(EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.1).CpGMethylation), "weighted level = (10 + 5 + 2.5) / 30");
            foreach (double bad in new[] { -0.1, 1.1, double.NaN, double.PositiveInfinity })
                Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, bad), $"cutoff {bad}");
        });
    }

    // M14 — Empty site list → all-zero profile
    [Test]
    public void GenerateMethylationProfile_NoSites_ReturnsZeros()
    {
        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(Array.Empty<MethylationSite>(), 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(profile.GlobalMethylation, Is.EqualTo(0.0), "Global = 0 for empty input");
            Assert.That(profile.CpGMethylation, Is.EqualTo(0.0), "CpG = 0");
            Assert.That(profile.CHGMethylation, Is.EqualTo(0.0), "CHG = 0");
            Assert.That(profile.CHHMethylation, Is.EqualTo(0.0), "CHH = 0");
            Assert.That(profile.TotalCpGSites, Is.EqualTo(0), "0 CpG sites");
            Assert.That(profile.MethylatedCpGSites, Is.EqualTo(0), "0 methylated CpG sites");
            Assert.That(profile.MethylationByPosition, Is.Empty, "No positions");
        });
    }

    #endregion
    #region Bismark oracle and both strands (EPIGEN-METHYL-001 F12)

    // Corpus produced by running the unmodified Bismark v0.24.2 `methylation_call` (perl) on 400 random
    // A/C/G/T/N sequences: letters Z = CpG, X = CHG, H = CHH, U = unknown context (N), . = not a cytosine.
    private static List<(string Genomic, string Top, string Bottom)> LoadBismarkCorpus()
    {
        using var stream = typeof(EpigeneticsAnalyzer_Methylation_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.bismark_context_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var rows = new List<(string, string, string)>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            rows.Add((f[0], f[1], f[2]));
        }
        return rows;
    }

    private static MethylationType? FromBismarkLetter(char c) => c switch
    {
        'Z' => MethylationType.CpG,
        'X' => MethylationType.CHG,
        'H' => MethylationType.CHH,
        _ => null, // '.', 'U' (unknown context)
    };

    // Top strand: GetMethylationContext / FindMethylationSites = Bismark CT-branch classification.
    [Test]
    public void GetMethylationContext_TopStrand_EqualsBismarkOnOracleCorpus()
    {
        var corpus = LoadBismarkCorpus();
        int positions = 0, classified = 0;
        var mismatches = new List<string>();
        foreach (var (g, top, _) in corpus)
        {
            Assert.That(top.Length, Is.EqualTo(g.Length - 2));
            var found = EpigeneticsAnalyzer.FindMethylationSites(g)
                .Where(x => x.Position < g.Length - 2)
                .ToDictionary(x => x.Position, x => x.Type);
            for (int i = 0; i < top.Length; i++)
            {
                positions++;
                var expected = FromBismarkLetter(top[i]);
                if (expected != null) classified++;
                if (EpigeneticsAnalyzer.GetMethylationContext(g, i) != expected
                    || (found.TryGetValue(i, out var t) ? t : (MethylationType?)null) != expected)
                    mismatches.Add($"{g} @{i}: Bismark {top[i]}");
            }
        }

        Assert.That(corpus, Has.Count.EqualTo(400));
        Assert.That(classified, Is.GreaterThan(2000), "the corpus must exercise all three contexts");
        Assert.That(mismatches, Is.Empty);
    }

    // Bottom strand: reverse-strand classification = Bismark GA-branch (OB read) classification.
    [Test]
    public void GetMethylationContext_ReverseStrand_EqualsBismarkOnOracleCorpus()
    {
        var corpus = LoadBismarkCorpus();
        int classified = 0;
        var mismatches = new List<string>();
        foreach (var (g, _, bottom) in corpus)
        {
            Assert.That(bottom.Length, Is.EqualTo(g.Length - 2));
            // Bismark GA call k describes forward position k + 2 (two upstream flank bases).
            var found = EpigeneticsAnalyzer.FindMethylationSites(g, includeReverseStrand: true)
                .Where(x => x.ReverseStrand && x.Position >= 2)
                .ToDictionary(x => x.Position, x => x.Type);
            for (int k = 0; k < bottom.Length; k++)
            {
                int pos = k + 2;
                var expected = FromBismarkLetter(bottom[k]);
                if (expected != null) classified++;
                if (EpigeneticsAnalyzer.GetMethylationContext(g, pos, reverseStrand: true) != expected
                    || (found.TryGetValue(pos, out var t) ? t : (MethylationType?)null) != expected)
                    mismatches.Add($"{g} @{pos}: Bismark {bottom[k]}");
            }
        }

        Assert.That(classified, Is.GreaterThan(2000));
        Assert.That(mismatches, Is.Empty);
    }

    // Classifying the G at i on the reverse strand = classifying the cytosine at L-1-i in the reverse complement,
    // for every position (including the edges the Bismark flank convention does not cover).
    [Test]
    public void GetMethylationContext_ReverseStrand_EqualsForwardOfReverseComplement()
    {
        foreach (var (g, _, _) in LoadBismarkCorpus())
        {
            string rc = SequenceExtensions.ReverseComplementAcgt(g, nonAcgt: 'N');
            for (int i = 0; i < g.Length; i++)
            {
                Assert.That(EpigeneticsAnalyzer.GetMethylationContext(g, i, reverseStrand: true),
                    Is.EqualTo(EpigeneticsAnalyzer.GetMethylationContext(rc, g.Length - 1 - i)),
                    $"{g} @{i}");
            }
        }
    }

    // Worked example: both strands of CGACAGCAA (C0 G1 A2 C3 A4 G5 C6 A7 A8).
    [Test]
    public void FindMethylationSites_BothStrands_ReturnsExactSites()
    {
        var sites = EpigeneticsAnalyzer.FindMethylationSites("CGACAGCAA", includeReverseStrand: true).ToList();

        Assert.That(sites.Select(x => (x.Position, x.Type, x.Context, x.ReverseStrand)), Is.EqualTo(new[]
        {
            (0, MethylationType.CpG, "CGA", false),
            (1, MethylationType.CpG, "CG", true),   // G1: C on the bottom strand, next = comp(C0) = G
            (3, MethylationType.CHG, "CAG", false),
            (5, MethylationType.CHG, "CTG", true),  // G5: comp(G5) C, comp(A4) T, comp(C3) G
            (6, MethylationType.CHH, "CAA", false),
        }));
    }

    // The default (top strand only) behaviour and the existing record shape are unchanged.
    [Test]
    public void FindMethylationSites_DefaultIsTopStrandOnly()
    {
        var sites = EpigeneticsAnalyzer.FindMethylationSites("CGACAGCAA").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(sites, Has.Count.EqualTo(3));
            Assert.That(sites.Any(x => x.ReverseStrand), Is.False);
            Assert.That(EpigeneticsAnalyzer.FindMethylationSites("cgacagcaa", true).Select(x => (x.Position, x.Context)),
                Is.EqualTo(EpigeneticsAnalyzer.FindMethylationSites("CGACAGCAA", true).Select(x => (x.Position, x.Context))),
                "case-insensitive on the reverse strand too");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("CAGG", 0, reverseStrand: true), Is.Null,
                "a C is not a reverse-strand cytosine (its complement is G)");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("NG", 1, reverseStrand: true), Is.Null,
                "N upstream of the G: unknown context (Bismark U)");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("CG", 1, reverseStrand: true), Is.EqualTo(MethylationType.CpG),
                "terminal reverse-strand CpG needs only two bases");
            Assert.That(EpigeneticsAnalyzer.GetMethylationContext("AG", 1, reverseStrand: true), Is.Null,
                "reverse-strand CHG/CHH needs a third (second upstream) base");
        });
    }

    #endregion

    #region Binomial-gated weighted methylation level (EPIGEN-METHYL-001 F13)

    // Schultz et al. 2012 Figure 1 / text: a site with 90 methylated of 100 reads and one with 1 of 2 reads.
    [Test]
    public void GenerateMethylationProfile_SchultzTextExample_WeightedVersusMean()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.9, 100),
            new MethylationSite(1, MethylationType.CpG, "CG", 0.5, 2),
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.That(profile.CpGMethylation, Is.EqualTo(91.0 / 102.0).Within(1e-12),
            "weighted = (90 + 1) / (100 + 2); the mean of the two fractions would be 0.7");
    }

    // Box 1: sites that fail the binomial test stay in the denominator but contribute no methylated reads.
    // Values from scipy.stats.binom.sf: P(X>=1 | n=100, p=0.01) = 0.6339676587267705 (not significant),
    // P(X>=50 | n=100, p=0.01) = 6.2e-72 (significant).
    [Test]
    public void GenerateMethylationProfile_BinomialGate_FailingSiteContributesNoMethylatedReads()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.01, 100),  // 1/100: background level
            new MethylationSite(1, MethylationType.CpG, "CG", 0.50, 100),  // 50/100
        };

        var gated = EpigeneticsAnalyzer.GenerateMethylationProfile(sites, nonConversionRate: 0.01);
        var plain = EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(gated.CpGMethylation, Is.EqualTo(50.0 / 200.0).Within(1e-12), "only the 50 methylated reads count");
            Assert.That(gated.GlobalMethylation, Is.EqualTo(50.0 / 200.0).Within(1e-12));
            Assert.That(gated.TotalCpGSites, Is.EqualTo(2));
            Assert.That(gated.MethylatedCpGSites, Is.EqualTo(1), "one CpG passes the test");
            Assert.That(gated.MethylationByPosition, Is.EqualTo(new[] { (0, 0.01), (1, 0.50) }), "raw per-site levels");
            Assert.That(plain.CpGMethylation, Is.EqualTo(51.0 / 200.0).Within(1e-12), "ungated profile keeps the background read");
        });
    }

    // Context classes are corrected separately (methylpy mc_class); no coverage / no methylated read → untested.
    [Test]
    public void GenerateMethylationProfile_BinomialGate_UntestableSitesAndEmptyInput()
    {
        var sites = new[]
        {
            new MethylationSite(0, MethylationType.CpG, "CG", 0.0, 30),    // no methylated read: unmethylated
            new MethylationSite(1, MethylationType.CHH, "CAA", 1.0, 0),    // no coverage: cannot be tested
        };

        var profile = EpigeneticsAnalyzer.GenerateMethylationProfile(sites, 0.005);
        var empty = EpigeneticsAnalyzer.GenerateMethylationProfile(Array.Empty<MethylationSite>(), 0.005);

        Assert.Multiple(() =>
        {
            Assert.That(profile.CpGMethylation, Is.EqualTo(0.0));
            Assert.That(profile.CHHMethylation, Is.EqualTo(0.0), "zero coverage → level 0, no unweighted fallback");
            Assert.That(profile.MethylatedCpGSites, Is.EqualTo(0));
            Assert.That(empty.GlobalMethylation, Is.EqualTo(0.0));
            Assert.That(empty.MethylationByPosition, Is.Empty);
        });
    }

    // 250 random profiles against scipy.stats.binom.sf + scipy.stats.false_discovery_control(method="bh") per context.
    [Test]
    public void GenerateMethylationProfile_BinomialGate_EqualsScipyOracleCorpus()
    {
        using var stream = typeof(EpigeneticsAnalyzer_Methylation_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.methylation_profile_binomial_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        int cases = 0, withCalls = 0;
        var mismatches = new List<string>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            double nc = double.Parse(f[0], CultureInfo.InvariantCulture), fdr = double.Parse(f[1], CultureInfo.InvariantCulture);
            var sites = f[2].Split(';').Select(x =>
            {
                var a = x.Split(':');
                int m = int.Parse(a[2], CultureInfo.InvariantCulture), n = int.Parse(a[3], CultureInfo.InvariantCulture);
                return new MethylationSite(int.Parse(a[1], CultureInfo.InvariantCulture), Enum.Parse<MethylationType>(a[0]),
                    a[0], n == 0 ? 0.0 : (double)m / n, n);
            }).ToList();

            var r = EpigeneticsAnalyzer.GenerateMethylationProfile(sites, nc, fdr);
            double[] exp = f.Skip(3).Take(4).Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();
            int totalCpG = int.Parse(f[7], CultureInfo.InvariantCulture), methCpG = int.Parse(f[8], CultureInfo.InvariantCulture);
            cases++;
            if (exp[0] > 0) withCalls++;
            bool ok = Math.Abs(r.GlobalMethylation - exp[0]) < 1e-12 && Math.Abs(r.CpGMethylation - exp[1]) < 1e-12
                && Math.Abs(r.CHGMethylation - exp[2]) < 1e-12 && Math.Abs(r.CHHMethylation - exp[3]) < 1e-12
                && r.TotalCpGSites == totalCpG && r.MethylatedCpGSites == methCpG;
            if (!ok) mismatches.Add(line);
        }

        Assert.That(cases, Is.EqualTo(250));
        Assert.That(withCalls, Is.GreaterThan(200), "most cases must contain significant sites");
        Assert.That(mismatches, Is.Empty);
    }

    #endregion

    #region Argument validation (EPIGEN-METHYL-001 F14)

    [Test]
    public void GenerateMethylationProfile_InvalidSites_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(null!, 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(
                new[] { new MethylationSite(0, MethylationType.CpG, "CG", 1.5, 10) }, 0.5), "level > 1");
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(
                new[] { new MethylationSite(0, MethylationType.CpG, "CG", -0.1, 10) }, 0.5), "level < 0");
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(
                new[] { new MethylationSite(0, MethylationType.CpG, "CG", double.NaN, 10) }, 0.5), "NaN level");
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(
                new[] { new MethylationSite(0, MethylationType.CpG, "CG", 0.5, -1) }, 0.5), "negative coverage");
        });
    }

    [Test]
    public void GenerateMethylationProfile_BinomialOverload_InvalidParameters_Throw()
    {
        var ok = new[] { new MethylationSite(0, MethylationType.CpG, "CG", 0.5, 10) };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(ok, -0.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(ok, 1.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(ok, double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(ok, 0.01, 0.0));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(ok, 0.01, 1.5));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.GenerateMethylationProfile(null!, 0.01));
        });
    }

    #endregion
}
