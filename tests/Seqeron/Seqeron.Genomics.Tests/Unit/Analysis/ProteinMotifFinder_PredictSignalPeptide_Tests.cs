// PROTMOTIF-SP-001 — Signal Peptide Cleavage-Site Prediction (von Heijne 1986 weight matrix)
// Evidence: docs/Evidence/PROTMOTIF-SP-001-Evidence.md
// TestSpec: tests/TestSpecs/PROTMOTIF-SP-001.md
// Source:   von Heijne G (1986) Nucleic Acids Res 14(11):4683-4690; EMBOSS 6.6.0 sigcleave (data/Esig.euk, sigcleave.c).

using System.Globalization;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Canonical tests for PROTMOTIF-SP-001: von Heijne (1986) signal-peptide cleavage-site prediction.
/// Expected values are derived from the EMBOSS <c>sigcleave</c> reference output and an independent
/// re-derivation of the log-odds score (natural log of observed/expected residue frequency).
/// </summary>
[TestFixture]
[Category("PROTMOTIF-SP-001")]
public class ProteinMotifFinder_PredictSignalPeptide_Tests
{
    #region Evidence-sourced constants

    // UniProt P17644 (ACH2_DROME), 576 aa — the EMBOSS sigcleave worked example.
    // Source: https://rest.uniprot.org/uniprotkb/P17644.fasta (accessed 2026-06-14)
    private const string Ach2Drome =
        "MAPGCCTTRPRPIALLAHIWRHCKPLCLLLVLLLLCETVQANPDAKRLYDDLLSNYNRLI" +
        "RPVSNNTDTVLVKLGLRLSQLIDLNLKDQILTTNVWLEHEWQDHKFKWDPSEYGGVTELY" +
        "VPSEHIWLPDIVLYNNADGEYVVTTMTKAILHYTGKVVWTPPAIFKSSCEIDVRYFPFDQ" +
        "QTCFMKFGSWTYDGDQIDLKHISQKNDKDNKVEIGIDLREYYPSVEWDILGVPAERHEKY" +
        "YPCCAEPYPDIFFNITLRRKTLFYTVNLIIPCVGISYLSVLVFYLPADSGEKIALCISIL" +
        "LSQTMFFLLISEIIPSTSLALPLLGKYLLFTMLLVGLSVVITIIILNIHYRKPSTHKMRP" +
        "WIRSFFIKRLPKLLLMRVPKDLLRDLAANKINYGLKFSKTKFGQALMDEMQMNSGGSSPD" +
        "SLRRMQGRVGAGGCNGMHVTTATNRFSGLVGALGGGLSTLSGYNGLPSVLSGLDDSLSDV" +
        "AARKKYPFELEKAIHNVMFIQHHMQRQDEFNAEDQDWGFVAMVMDRLFLWLFMIASLVGT" +
        "FVILGEAPSLYDDTKAIDVQLSDVAKQIYNLTEKKN";

    // EMBOSS sigcleave: "Maximum score 13.739"; mature peptide starts at residue 42.
    // Independent re-derivation: Score = 13.7390400704164 at mature-start index 42.
    private const int Ach2ExpectedCleavagePosition = 42;
    private const double Ach2ExpectedScore = 13.7390400704164;

    // Runner-up site reported by EMBOSS ("(2) 26->38", mature start 39): score 12.135281025149874.
    private const double Ach2RunnerUpScore = 12.135281025149874;

    // The 15-residue scoring window (positions -13..+2 inclusive) ending at -1 = A (residue 41),
    // with +1 = N (residue 42, mature start) and +2 = P (residue 43). EMBOSS shows -13..-1 = "LLVLLLLCETVQA".
    private const string Ach2ExpectedWindow = "LLVLLLLCETVQANP";

    #endregion

    #region MUST: ACH2_DROME reference example

    // M1 — EMBOSS sigcleave worked example: mature protein starts at residue 42.
    [Test]
    public void PredictSignalPeptide_Ach2Drome_ReturnsCleavagePosition42()
    {
        var sp = PredictSignalPeptide(Ach2Drome);

        Assert.That(sp, Is.Not.Null, "ACH2_DROME must yield a best site");
        Assert.That(sp!.Value.CleavagePosition, Is.EqualTo(Ach2ExpectedCleavagePosition),
            "EMBOSS sigcleave reports the mature protein starting at residue 42 (cleavage 41|42)");
    }

    // M2 — von Heijne weight at the best site equals EMBOSS's "Maximum score 13.739".
    [Test]
    public void PredictSignalPeptide_Ach2Drome_ScoreMatchesEmboss()
    {
        var sp = PredictSignalPeptide(Ach2Drome);

        Assert.That(sp, Is.Not.Null, "ACH2_DROME must yield a best site");
        Assert.That(sp!.Value.Score, Is.EqualTo(Ach2ExpectedScore).Within(1e-3),
            "Sum of log-odds weights over positions -13..+2 must equal EMBOSS maximum score 13.739");
    }

    // M3 — SignalSequence is residues 1..41; WindowSequence is the 15-residue -13..+2 window.
    [Test]
    public void PredictSignalPeptide_Ach2Drome_SignalAndWindowSequences()
    {
        var sp = PredictSignalPeptide(Ach2Drome);

        Assert.That(sp, Is.Not.Null, "ACH2_DROME must yield a best site");
        Assert.Multiple(() =>
        {
            Assert.That(sp!.Value.SignalSequence, Is.EqualTo(Ach2Drome.Substring(0, 41)),
                "Signal peptide = residues 1..CleavagePosition-1 (the 41 residues before the mature start)");
            Assert.That(sp.Value.WindowSequence, Is.EqualTo(Ach2ExpectedWindow),
                "Scoring window -13..+2 ends at -1=A (res 41); EMBOSS shows -13..-1 = LLVLLLLCETVQA");
        });
    }

    // M4 — the returned site is the global argmax: strictly higher than the known runner-up site.
    [Test]
    public void PredictSignalPeptide_Ach2Drome_IsGlobalArgmax()
    {
        var sp = PredictSignalPeptide(Ach2Drome);

        Assert.That(sp, Is.Not.Null, "ACH2_DROME must yield a best site");
        Assert.That(sp!.Value.Score, Is.GreaterThan(Ach2RunnerUpScore),
            "Best score 13.739 must strictly exceed the EMBOSS runner-up (mature start 39) score 12.135");
    }

    // M5 — Score >= 3.5 default threshold => flagged as a likely signal peptide.
    [Test]
    public void PredictSignalPeptide_Ach2Drome_IsLikelySignalPeptide()
    {
        var sp = PredictSignalPeptide(Ach2Drome);

        Assert.That(sp, Is.Not.Null, "ACH2_DROME must yield a best site");
        Assert.That(sp!.Value.IsLikelySignalPeptide, Is.True,
            "Score 13.739 >= default minWeight 3.5 → likely signal peptide (EMBOSS acceptance level)");
    }

    #endregion

    #region MUST: log-odds formula and preconditions

    // M10 — Score equals the hand-summed log-odds for a controlled 15-residue window.
    // A 15-residue input has two sites with 13 upstream residues: mature start 14 (full window) and 15 (no +2).
    // EMBOSS sigcleave on this sequence: 3.243 at 2->14 (mature start 15) and 3.146 at 1->13.
    [Test]
    public void PredictSignalPeptide_LogOddsFormula_MatchesHandComputation()
    {
        // 15 residues: AAAAAAAAAAAGAN  -> deliberately uses A (rich at -1, col 12) and G.
        // Independently computed via S(i)=Σ ln(count/expect) using EMBOSS data/Esig.euk.
        const string seq = "AAAAAAAAAAAAGAN";
        var sp = PredictSignalPeptide(seq);

        Assert.That(sp, Is.Not.Null, "15-residue sequence must yield a best site");

        // Externally re-derived value (independent Python re-implementation using the verbatim
        // EMBOSS 6.6.0 data/Esig.euk matrix and natural-log transform): the best window of
        // "AAAAAAAAAAAAGAN" scores 3.2425554865825688. Asserting this literal — rather than only
        // comparing to the test's own HandScoreEukaryotic helper — locks the score to a value
        // sourced outside the production code path.
        const double externallyComputedScore = 3.2425554865825688;
        Assert.That(sp!.Value.Score, Is.EqualTo(externallyComputedScore).Within(1e-12),
            "Score must equal the externally re-derived sum of ln(count/expect) log-odds weights");

        // Independent re-derivation cross-check (separate matrix copy, separate code path).
        double expected = HandScoreEukaryotic(seq, sp.Value.CleavagePosition - 1);
        Assert.That(sp.Value.Score, Is.EqualTo(expected).Within(1e-9),
            "Score must equal the sum of ln(count/expect) log-odds weights over the window");
    }

    // M6 — null input returns null.
    [Test]
    public void PredictSignalPeptide_NullInput_ReturnsNull()
    {
        Assert.That(PredictSignalPeptide(null!), Is.Null, "Null sequence must return null");
    }

    // M7 — empty input returns null.
    [Test]
    public void PredictSignalPeptide_EmptyInput_ReturnsNull()
    {
        Assert.That(PredictSignalPeptide(""), Is.Null, "Empty sequence must return null");
    }

    // M8 — sequence shorter than one full 15-residue window returns null.
    [Test]
    public void PredictSignalPeptide_ShorterThanWindow_ReturnsNull()
    {
        Assert.That(PredictSignalPeptide("MKTLLLTLVVVTLV"), Is.Null,
            "A 14-residue sequence is below the 15-residue window minimum → null");
    }

    // M9 — exactly 15 residues yields a (single-window) result.
    [Test]
    public void PredictSignalPeptide_ExactlyWindowLength_ReturnsResult()
    {
        var sp = PredictSignalPeptide("AAAAAAAAAAAAGAN");

        Assert.That(sp, Is.Not.Null, "A 15-residue sequence must yield a result");
        Assert.That(sp!.Value.CleavagePosition, Is.InRange(1, 15),
            "INV-02: cleavage position must be within [1, length]");
    }

    #endregion

    #region SHOULD

    // S1 — case-insensitive: lower-case input produces identical site and score.
    [Test]
    public void PredictSignalPeptide_CaseInsensitive()
    {
        var upper = PredictSignalPeptide(Ach2Drome);
        var lower = PredictSignalPeptide(Ach2Drome.ToLowerInvariant());

        Assert.That(upper, Is.Not.Null);
        Assert.That(lower, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(lower!.Value.CleavagePosition, Is.EqualTo(upper!.Value.CleavagePosition),
                "Cleavage position must be identical regardless of case");
            Assert.That(lower.Value.Score, Is.EqualTo(upper!.Value.Score).Within(1e-12),
                "Score must be identical regardless of case (input is upper-cased)");
        });
    }

    // S2 — raising minWeight above the score flips the likelihood flag but not the selection.
    [Test]
    public void PredictSignalPeptide_MinWeightAboveScore_NotLikelyButSameSite()
    {
        var sp = PredictSignalPeptide(Ach2Drome, minWeight: 14.0);

        Assert.That(sp, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(sp!.Value.CleavagePosition, Is.EqualTo(Ach2ExpectedCleavagePosition),
                "Threshold does not change the argmax site");
            Assert.That(sp.Value.Score, Is.EqualTo(Ach2ExpectedScore).Within(1e-3),
                "Threshold does not change the score");
            Assert.That(sp.Value.IsLikelySignalPeptide, Is.False,
                "Score 13.739 < minWeight 14.0 → not flagged as likely");
        });
    }

    // S3 — prokaryotic matrix gives a distinct score (different matrix, data/Esig.pro).
    [Test]
    public void PredictSignalPeptide_ProkaryoticMatrix_DiffersFromEukaryotic()
    {
        var euk = PredictSignalPeptide(Ach2Drome, prokaryote: false);
        var pro = PredictSignalPeptide(Ach2Drome, prokaryote: true);

        Assert.That(euk, Is.Not.Null);
        Assert.That(pro, Is.Not.Null);
        Assert.That(pro!.Value.Score, Is.Not.EqualTo(euk!.Value.Score).Within(1e-6),
            "Prokaryotic (Esig.pro) and eukaryotic (Esig.euk) matrices produce different scores");
    }

    #endregion

    #region COULD

    // C1 — non-standard residues (X) contribute 0 and must not throw.
    [Test]
    public void PredictSignalPeptide_NonStandardResidue_NoThrow()
    {
        // X is not in the 20-residue matrix; it must be skipped (contributes 0), not crash.
        string seq = "AAAAAXAAAAAAGAN";
        SignalPeptide? sp = null;

        Assert.DoesNotThrow(() => sp = PredictSignalPeptide(seq),
            "Non-standard residue X must be tolerated (skipped), not throw");
        Assert.That(sp, Is.Not.Null, "A 15-residue sequence still yields a windowed result");
    }

    // U+017F (long s) is not Ser: it has no matrix row, like X (char.ToUpperInvariant folds it to 'S').
    [Test]
    public void PredictSignalPeptide_LongS_IsScoredAsUnknownResidue()
    {
        string WithMinusEleven(char residue) => Ach2Drome[..30] + residue + Ach2Drome[31..];

        double longS = PredictSignalPeptide(WithMinusEleven('\u017F'))!.Value.Score;

        Assert.Multiple(() =>
        {
            Assert.That(longS, Is.EqualTo(PredictSignalPeptide(WithMinusEleven('X'))!.Value.Score));
            Assert.That(longS, Is.Not.EqualTo(PredictSignalPeptide(WithMinusEleven('S'))!.Value.Score));
        });
    }

    [Test]
    public void PredictSignalPeptide_LongS_IsKeptInSignalSequence()
    {
        // Residue 5 lies in the signal sequence but outside the -13..+2 window.
        var sp = PredictSignalPeptide(Ach2Drome[..4] + '\u017F' + Ach2Drome[5..]);

        Assert.That(sp!.Value.SignalSequence, Is.EqualTo("MAPG\u017FCTTRPRPIALLAHIWRHCKPLCLLLVLLLLCETVQA"));
    }

    [Test]
    public void PredictSignalPeptide_LongS_IsKeptInWindowSequence()
    {
        var sp = PredictSignalPeptide(Ach2Drome[..30] + '\u017F' + Ach2Drome[31..]);

        Assert.That(sp!.Value.WindowSequence, Is.EqualTo("LL\u017FLLLLCETVQANP"));
    }

    #endregion

    #region Scan options, hit list and N-terminal windows (reference: EMBOSS 6.6.0 sigcleave binary)

    // UniProt P0A910 (OMPA_ECOLI), residues 1..60; signal peptide 1..21 (experimental).
    private const string OmpA = "MKKTAIAIAVALAGFATVAQAAPKDNTWYTGAKLGWSQYHDTGFINNNGPTHENQLGAGA";

    // UniProt Q9H1E1 (RNAS7_HUMAN); signal peptide 1..28 (experimental).
    private const string Rnas7 =
        "MAPARAGFCPLLLLLLLGLWVAEIPVSAKPKGMTSSQWFKIQHMQPSPQACNSAMKNINKHTKRCKDLNTFLHEPFSSVAATCQTPKIACKNGDKNCHQSHGAVSL" +
        "TMCKLTSGKHPNCRYKEKRQNKSYVVACKPPQKKDSQQFHLVPVHLDRVL";

    // UniProt C0HMD7 (human, cytosolic, no signal peptide).
    private const string CytosolicC0Hmd7 =
        "MVNRHLASQGLAVKTESSVWAHSMRDCWTSVFGAGKNGELLWISIPVACHCEQCPVLLLPAALADVLSTSSRKFSNASSALLSPRADMVSAVIPGAPLMMLKKKEL" +
        "KDETKNKTACKHLCSCCPQSPLPGYCQLPGPTFPKDQPGHSEGQR";

    // M11 — the published sigcleave report for ACH2_DROME: nine hits above 3.5, best first.
    [Test]
    public void FindSignalPeptideCleavageSites_Ach2Drome_EqualsPublishedSigcleaveReport()
    {
        var hits = FindSignalPeptideCleavageSites(Ach2Drome);

        // Mature start = last residue of the reported span + 1 ("residues 29->41" → 42).
        Assert.That(hits.Select(h => (h.CleavagePosition, Math.Round(h.Score, 3))), Is.EqualTo(new[]
        {
            (42, 13.739), (39, 12.135), (41, 10.465), (541, 7.360), (343, 6.981),
            (37, 5.057), (44, 4.026), (540, 3.751), (321, 3.632),
        }));
        Assert.Multiple(() =>
        {
            Assert.That(hits[3].WindowSequence, Is.EqualTo("FLWLFMIASLVGTFV"));
            Assert.That(hits[3].SignalSequence, Is.EqualTo(Ach2Drome[..540]));
            Assert.That(hits.All(h => h.IsLikelySignalPeptide), Is.True);
            Assert.That(hits[0], Is.EqualTo(PredictSignalPeptide(Ach2Drome)));
        });
    }

    // M12 — von Heijne (1986) scores the first 40 positions only: ACH2 site 39, not 42.
    [Test]
    public void PredictSignalPeptide_VonHeijne1986_SearchesFirst40Positions()
    {
        var sp = PredictSignalPeptide(Ach2Drome, SignalPeptideScanOptions.VonHeijne1986);

        Assert.That(sp, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(sp!.Value.CleavagePosition, Is.EqualTo(39));
            Assert.That(sp.Value.Score, Is.EqualTo(Ach2RunnerUpScore).Within(1e-9));
            Assert.That(sp.Value.IsLikelySignalPeptide, Is.True);
        });
    }

    // M13 — a cytosolic protein: the whole-chain scan accepts an internal site, the 1986 procedure rejects the protein.
    [Test]
    public void PredictSignalPeptide_CytosolicProtein_RejectedByVonHeijne1986Only()
    {
        var wholeChain = PredictSignalPeptide(CytosolicC0Hmd7)!.Value;
        var original = PredictSignalPeptide(CytosolicC0Hmd7, SignalPeptideScanOptions.VonHeijne1986)!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(wholeChain.CleavagePosition, Is.EqualTo(69));
            Assert.That(wholeChain.Score, Is.EqualTo(6.0805564080342105).Within(1e-9));
            Assert.That(wholeChain.IsLikelySignalPeptide, Is.True);
            Assert.That(original.CleavagePosition, Is.EqualTo(30));
            Assert.That(original.Score, Is.EqualTo(-0.6854698974822833).Within(1e-9));
            Assert.That(original.IsLikelySignalPeptide, Is.False);
        });
    }

    // M14 — zero count at −1 (V): 1/161 (1986) keeps site 23 best, 1e-10 (1987, sigcleave) moves it to the true site 29.
    [Test]
    public void PredictSignalPeptide_ZeroCountRule_ChangesBestSite()
    {
        var rule1987 = PredictSignalPeptide(Rnas7, new SignalPeptideScanOptions(SearchLength: 40))!.Value;
        var rule1986 = PredictSignalPeptide(Rnas7, SignalPeptideScanOptions.VonHeijne1986)!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(rule1987.CleavagePosition, Is.EqualTo(29));
            Assert.That(rule1987.Score, Is.EqualTo(6.0788413665411).Within(1e-9));
            Assert.That(rule1986.CleavagePosition, Is.EqualTo(23));
            Assert.That(rule1986.Score, Is.EqualTo(6.349596225633819).Within(1e-9));
        });
    }

    // M15 — prokaryotic matrix value (sigcleave -prokaryote: 17.007 at residues 9->21).
    [Test]
    public void PredictSignalPeptide_OmpA_ProkaryoticScoreMatchesSigcleave()
    {
        var sp = PredictSignalPeptide(OmpA, new SignalPeptideScanOptions(
            Prokaryote: true, MinWeight: ProkaryoticMinWeight, SearchLength: VonHeijneSearchLength))!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(sp.CleavagePosition, Is.EqualTo(22), "experimental signal peptide 1..21");
            Assert.That(sp.Score, Is.EqualTo(17.006909194440748).Within(1e-9));
            Assert.That(sp.SignalSequence, Is.EqualTo("MKKTAIAIAVALAGFATVAQA"));
            Assert.That(sp.IsLikelySignalPeptide, Is.True);
        });
    }

    // M16 — single cells of the +2 column, isolated by replacing the last residue by X (contributes 0).
    // Counts and Expect values from data/Esig.euk and data/Esig.pro.
    [TestCase(false, 'N', 7.0, 7.1)]
    [TestCase(false, 'P', 22.0, 7.4)]
    [TestCase(true, 'E', 8.0, 2.2)]
    [TestCase(true, 'Y', 1.0, 1.3)] // zero count → 1
    public void PredictSignalPeptide_PlusTwoColumn_IsLogCountOverExpect(bool prokaryote, char plusTwo, double count, double expect)
    {
        var options = new SignalPeptideScanOptions(prokaryote, SearchLength: 14);
        double with = PredictSignalPeptide("AAAAAAAAAAAAAA" + plusTwo, options)!.Value.Score;
        double without = PredictSignalPeptide("AAAAAAAAAAAAAAX", options)!.Value.Score;

        Assert.That(with - without, Is.EqualTo(Math.Log(count / expect)).Within(1e-12));
    }

    // M17 — a site needs 13 upstream residues. A window cut at the N-terminus would skip the −3/−1 penalties:
    // AQP… used to be accepted as a one-residue signal peptide (score 4.0).
    [TestCase("AQPDEKRDEKRDEKRDEKRDEKRDEKRDEKR")]
    [TestCase("LLLAADEKRDEKRDEKRDEKRDEKRDEKRDEKR")]
    public void PredictSignalPeptide_WindowCutAtNTerminus_IsNotASite(string protein)
    {
        var sp = PredictSignalPeptide(protein)!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(sp.CleavagePosition, Is.GreaterThanOrEqualTo(14));
            Assert.That(sp.WindowSequence, Has.Length.GreaterThanOrEqualTo(14));
            Assert.That(sp.IsLikelySignalPeptide, Is.False);
            Assert.That(FindSignalPeptideCleavageSites(protein), Is.Empty);
        });
    }

    // M18 — search range limits.
    [Test]
    public void PredictSignalPeptide_SearchLength_Limits()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PredictSignalPeptide(Ach2Drome, new SignalPeptideScanOptions(SearchLength: 13)), Is.Null);
            Assert.That(PredictSignalPeptide(Ach2Drome, new SignalPeptideScanOptions(SearchLength: 14))!.Value.CleavagePosition, Is.EqualTo(14));
            Assert.That(PredictSignalPeptide(Ach2Drome, new SignalPeptideScanOptions(SearchLength: 42))!.Value.CleavagePosition, Is.EqualTo(42));
            Assert.That(PredictSignalPeptide(Ach2Drome, new SignalPeptideScanOptions(SearchLength: 41))!.Value.CleavagePosition, Is.EqualTo(39));
            Assert.That(() => PredictSignalPeptide(Ach2Drome, new SignalPeptideScanOptions(SearchLength: 0)), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => PredictSignalPeptide(Ach2Drome, null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(FindSignalPeptideCleavageSites(null!), Is.Empty);
            Assert.That(FindSignalPeptideCleavageSites("MKTLLLTLVVVTLV"), Is.Empty);
        });
    }

    // M19 — opt-in truncated windows: complete reports of the sigcleave binary for short sequences (oracle script, command `truncated`).
    // sigcleave lists scores above, we list scores at or above the threshold; hence the smallest positive number for its -minweight 0.
    [Test]
    public void FindSignalPeptideCleavageSites_TruncatedWindows_EqualsSigcleaveReport()
    {
        using var stream = typeof(ProteinMotifFinder_PredictSignalPeptide_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.SignalPeptide.sigcleave_truncated_windows.tsv")!;
        using var reader = new StreamReader(stream);
        int reports = 0, truncated = 0;
        Assert.Multiple(() =>
        {
            while (reader.ReadLine() is { } line)
            {
                string[] f = line.Split('\t');
                var expected = f[2].Split(' ', StringSplitOptions.RemoveEmptyEntries)
                    .Select(hit => hit.Split(':')).Select(hit => (Site: int.Parse(hit[0], CultureInfo.InvariantCulture), Score: double.Parse(hit[1], CultureInfo.InvariantCulture)))
                    .ToList();
                var options = new SignalPeptideScanOptions(f[1] == "pro", MinWeight: float.Epsilon, TruncatedWindows: true);
                var actual = FindSignalPeptideCleavageSites(f[0], options);

                // Sites with equal scores: sigcleave's sort leaves them in no particular order, except that the best site is the first of them.
                Assert.That(actual.Select(h => h.CleavagePosition), Is.EquivalentTo(expected.Select(h => h.Site)), line);
                Assert.That(actual.Select(h => h.Score), Is.EqualTo(expected.Select(h => h.Score)).Within(5.1e-4), line);
                if (expected.Count > 0)
                {
                    Assert.That(actual[0].CleavagePosition, Is.EqualTo(expected[0].Site), line);
                    Assert.That(PredictSignalPeptide(f[0], options), Is.EqualTo(actual[0]), line);
                }

                reports++;
                truncated += expected.Count(h => h.Site < 14);
            }
        });
        Assert.That((reports, truncated), Is.EqualTo((990, 1299)));
    }

    // M20 — the three rules of sigcleave.c: the best site may be a truncated one, then the truncated ones after it are listed too (and not
    // those before it); otherwise none is. Values: sigcleave, FASTA of these sequences, -minweight 0.
    [Test]
    public void FindSignalPeptideCleavageSites_TruncatedWindows_ListedFromTheBestSiteOn()
    {
        var options = new SignalPeptideScanOptions(MinWeight: 0, TruncatedWindows: true);

        var bestIsTruncated = FindSignalPeptideCleavageSites("LLLAADEKRSTNQGHPDEKR", options);
        var bestIsComplete = FindSignalPeptideCleavageSites("MLLLLLLAAAAADAKKKKDEDEDEDEDEK", options);
        var firstResidue = FindSignalPeptideCleavageSites("LWDDDDDDDDDDDDDDDDDDDDD", options);

        Assert.Multiple(() =>
        {
            Assert.That(bestIsTruncated.Select(h => (h.CleavagePosition, Math.Round(h.Score, 3))), Is.EqualTo(new[] { (4, 5.635), (5, 3.449), (6, 1.146) }));
            Assert.That((bestIsTruncated[0].SignalSequence, bestIsTruncated[0].WindowSequence), Is.EqualTo(("LLL", "LLLAA")));
            Assert.That(bestIsComplete.Select(h => (h.CleavagePosition, Math.Round(h.Score, 3))), Is.EqualTo(new[] { (15, 13.339) }));
            Assert.That(firstResidue.Select(h => (h.CleavagePosition, Math.Round(h.Score, 3), h.SignalSequence, h.WindowSequence)),
                Is.EqualTo(new[] { (1, 2.280, "", "LW"), (2, 0.094, "L", "LWD") }));
            Assert.That(FindSignalPeptideCleavageSites("LLLAADEKRSTNQGHPDEKR"), Is.Empty, "off by default");
            Assert.That(PredictSignalPeptide("LLLAADEKRSTNQGHPDEKR", options with { SearchLength = 3 })!.Value.CleavagePosition, Is.LessThanOrEqualTo(3));
            Assert.That(PredictSignalPeptide("", options), Is.Null);
        });
    }

    #endregion

    #region Helpers (independent re-derivation of the EMBOSS eukaryotic score)

    // Eukaryotic count matrix and Expect column, verbatim from EMBOSS 6.6.0 data/Esig.euk.
    private const string Residues = "ACDEFGHIKLMNPQRSTVWY";

    private static readonly int[][] Counts =
    {
        new[] { 16, 13, 14, 15, 20, 18, 18, 17, 25, 15, 47,  6, 80, 18,  6 }, // A
        new[] {  3,  6,  9,  7,  9, 14,  6,  8,  5,  6, 19,  3,  9,  8,  3 }, // C
        new[] {  0,  0,  0,  0,  0,  0,  0,  0,  5,  3,  0,  5,  0, 10, 11 }, // D
        new[] {  0,  0,  0,  1,  0,  0,  0,  0,  3,  7,  0,  7,  0, 13, 14 }, // E
        new[] { 13,  9, 11, 11,  6,  7, 18, 13,  4,  5,  0, 13,  0,  6,  4 }, // F
        new[] {  4,  4,  3,  6,  3, 13,  3,  2, 19, 34,  5,  7, 39, 10,  7 }, // G
        new[] {  0,  0,  0,  0,  0,  1,  1,  0,  5,  0,  0,  6,  0,  4,  2 }, // H
        new[] { 15, 15,  8,  6, 11,  5,  4,  8,  5,  1, 10,  5,  0,  8,  7 }, // I
        new[] {  0,  0,  0,  1,  0,  0,  1,  0,  0,  4,  0,  2,  0, 11,  9 }, // K
        new[] { 71, 68, 72, 79, 78, 45, 64, 49, 10, 23,  8, 20,  1,  8,  4 }, // L
        new[] {  0,  3,  7,  4,  1,  6,  2,  2,  0,  0,  0,  1,  0,  1,  2 }, // M
        new[] {  0,  1,  0,  1,  1,  0,  0,  0,  3,  3,  0, 10,  0,  4,  7 }, // N
        new[] {  2,  0,  2,  0,  0,  4,  1,  8, 20, 14,  0,  1,  3,  0, 22 }, // P
        new[] {  0,  0,  0,  1,  0,  6,  1,  0, 10,  8,  0, 18,  3, 19, 10 }, // Q
        new[] {  2,  0,  0,  0,  0,  1,  0,  0,  7,  4,  0, 15,  0, 12,  9 }, // R
        new[] {  9,  3,  8,  6, 13, 10, 15, 16, 26, 11, 23, 17, 20, 15, 10 }, // S
        new[] {  2, 10,  5,  4,  5, 13,  7,  7, 12,  6, 17,  8,  6,  3, 10 }, // T
        new[] { 20, 25, 15, 18, 13, 15, 11, 27,  0, 12, 32,  3,  0,  8, 17 }, // V
        new[] {  4,  3,  3,  1,  1,  2,  6,  3,  1,  3,  0,  9,  0,  2,  0 }, // W
        new[] {  0,  1,  4,  0,  0,  1,  3,  1,  1,  2,  0,  5,  0,  1,  7 }, // Y
    };

    private static readonly double[] Expect =
    {
        14.5, 4.5, 8.9, 10.0, 5.6, 12.1, 3.4, 7.4, 11.3, 12.1,
        2.7, 7.1, 7.4, 6.3, 7.6, 11.4, 9.7, 11.1, 1.8, 5.6,
    };

    /// <summary>
    /// Independent re-implementation of the EMBOSS log-odds score for candidate +1 index <paramref name="i"/>,
    /// summing ln(count/expect) over the 15-column window with the -3/-1 zero-count penalty (1e-10) and
    /// 1.0 elsewhere. Mirrors data/Esig.euk + sigcleave.c without sharing the production code path.
    /// </summary>
    private static double HandScoreEukaryotic(string seq, int i)
    {
        double total = 0.0;
        for (int col = 0; col < 15; col++)
        {
            int j = i - 13 + col;
            if (j < 0 || j >= seq.Length)
                continue;

            int row = Residues.IndexOf(char.ToUpperInvariant(seq[j]));
            if (row < 0)
                continue;

            double c = Counts[row][col];
            if (c == 0.0)
                c = (col == 10 || col == 12) ? 1.0e-10 : 1.0;

            total += Math.Log(c / Expect[row]);
        }

        return total;
    }

    #endregion

    [Test]
    public void SignalPeptide_NaNMinWeight_Throws()
    {
        var options = new ProteinMotifFinder.SignalPeptideScanOptions(MinWeight: double.NaN);
        Assert.Multiple(() =>
        {
            Assert.That(() => ProteinMotifFinder.PredictSignalPeptide(OmpA, minWeight: double.NaN),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("minWeight"));
            Assert.That(() => ProteinMotifFinder.PredictSignalPeptide(OmpA, options),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("options"));
            Assert.That(() => ProteinMotifFinder.FindSignalPeptideCleavageSites(OmpA, options),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("options"));
        });
    }
}
