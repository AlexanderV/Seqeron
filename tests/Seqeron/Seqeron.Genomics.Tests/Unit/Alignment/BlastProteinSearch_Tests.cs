using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// <see cref="BlastProteinSearch"/> against NCBI BLAST+ 2.12.0 <c>blastp -db</c> (values from the binary's XML output; the
/// random cross-check is <c>tools/review/oracles/B17/blastp_oracle.py</c>). The query holds X, B and Z, the database holds
/// the same protein twice, and every subject-query pair has several HSPs.
/// </summary>
[TestFixture]
public class BlastProteinSearch_Tests
{
    private const string Query = "VHKTAPGRQDKSGMWDYGAEXXXBZNCVVPCCAAEEQQILEWEQEMIAKFQCHNLIVYAV";

    private const string Duplicated =
        "VHKTAPGRADKSGMWDYGAEGHQMQNCKVNCCAHEEQQNLEWEQVMIAKFQCRNLIVYFFKCRFICPVQTPSLSHISMCDMWQSLQNSHTVHKTAPGRQDSIGMADYGIEF" +
        "HQMQNCVVPCCAAKEQQILYWEQEMAYKFQCSNCQVYAV";

    private const string Other = "VNYEGKAKMHFDWKRWVIDIWTLYIKCFFYWKPCQVMYSEVHALAPYFQDKSQMIDYIASVHRMQWCSVHCCSAEEQQCWEWEKYAPAWFQCHNLIVMAV";

    private static readonly string[] Database = [Duplicated, Other, Duplicated];

    // -comp_based_stats 0 (X scores -1, B/Z as in the BLAST+ toolkit matrix) and the default 2.
    [TestCase(BlastCompositionAdjustment.Mode.None, 249, 100.523, 8.83052e-34, 233, 94.3597, 2.34317e-31, 161, 66.6254, 5.32082e-21)]
    [TestCase(BlastCompositionAdjustment.Mode.Conditional, 236, 95.5153, 7.88174e-32, 221, 89.7373, 1.30258e-29, 155, 64.3142, 4.2324e-20)]
    public void Search_AllHsps_MatchBlastp(BlastCompositionAdjustment.Mode mode, int score1, double bits1, double e1,
        int score2, double bits2, double e2, int score3, double bits3, double e3)
    {
        var hits = BlastProteinSearch.Search(Query, Database,
            new BlastProteinSearch.Options { CompositionBasedStatistics = mode });

        // BLAST+ lists subjects with equal E-value and score by descending database position (s_EvalueCompareHSPLists).
        Assert.That(hits.Select(h => (h.SubjectIndex, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Identities)),
            Is.EqualTo(new[]
            {
                (2, 0, 57, 0, 57, 46), (2, 0, 59, 90, 149, 44), (0, 0, 57, 0, 57, 46), (0, 0, 59, 90, 149, 44),
                (1, 0, 59, 40, 99, 35),
            }));
        Assert.That(hits.Select(h => h.Score), Is.EqualTo(new[] { score1, score2, score1, score2, score3 }));
        Assert.Multiple(() =>
        {
            Assert.That(hits[0].BitScore, Is.EqualTo(bits1).Within(1e-3));
            Assert.That(hits[0].EValue, Is.EqualTo(e1).Within(e1 * 1e-5));
            Assert.That(hits[1].BitScore, Is.EqualTo(bits2).Within(1e-3));
            Assert.That(hits[1].EValue, Is.EqualTo(e2).Within(e2 * 1e-5));
            Assert.That(hits[4].BitScore, Is.EqualTo(bits3).Within(1e-3));
            Assert.That(hits[4].EValue, Is.EqualTo(e3).Within(e3 * 1e-5));
        });
    }

    [Test]
    public void Search_LowerCaseAndLimits()
    {
        var lower = BlastProteinSearch.Search(Query.ToLowerInvariant(), Database);
        Assert.That(lower, Is.EqualTo(BlastProteinSearch.Search(Query, Database)));
        Assert.That(BlastProteinSearch.Search(Query, Database, new BlastProteinSearch.Options { MaxTargetSequences = 1 })
            .Select(h => h.SubjectIndex), Is.EqualTo(new[] { 2, 2 }));
        Assert.That(BlastProteinSearch.Search("MK", Database), Is.Empty);
        Assert.That(BlastProteinSearch.Search(Query, []), Is.Empty);
    }

    [Test]
    public void Search_InvalidArguments_Throw()
    {
        Assert.That(() => BlastProteinSearch.Search(null!, Database), NUnit.Framework.Throws.ArgumentNullException);
        Assert.That(() => BlastProteinSearch.Search(Query, null!), NUnit.Framework.Throws.ArgumentNullException);
        foreach (var options in new[]
                 {
                     new BlastProteinSearch.Options { MaxEValue = 0 },
                     new BlastProteinSearch.Options { NeighborhoodThreshold = 0 },
                     new BlastProteinSearch.Options { TwoHitWindow = 2 },
                     new BlastProteinSearch.Options { MaxTargetSequences = 0 },
                 })
        {
            Assert.That(() => BlastProteinSearch.Search(Query, Database, options),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        }
    }

    private const string WeakQuery =
        "KEQVSSGAEPSNKPTEDLVPVKKIVLIGICWWNDCYDENGFSGYVDFRYPGNMGNSGDTPFHPRCFKEADDAKGGKVVISLSVELEPQTVNMLARQVRWQ" +
        "DMKIETYLKEKRGVWNYMYGVPCLAPLQLQLIESDGMVQGQPRYASTKDQSECSTCEVKMKRKLLSIYGQDLILQPESPFKDLLSETRACWKIQEVSDTG" +
        "STTHALTDFDGKCQPQNGEMMMNNLLLDALDTPGKLSSPSKTQTVGFAALNAYVVTGIIPACSDLGARVVGMHSTTANGSDIEPDNGSLFDNRAARINLE" +
        "GSCIKGVEPRSSEDTAIFPKRGNYSKIELGGAMCDSCVDQTGKTKELYDRWDGSLVLSLQKPISFELIVISADYFVGEGDAN";

    private const string WeakSubject =
        "KHEVDSTTEWSSRPGPGLVDTLSPLLPKYIALYEYFSEEITRGHKQDFDGAVSMGIGAEGTIAPDCPEEVLSKKYPVAALSGEEGEPEAVWAYQIVVSPH" +
        "DMTVELVNKDQAIMLEVPCPVTLLKWVHNLTVVFGARPHILSKYQLSKFGDEIAGQSRCGVIGPGYTIYVEPPTKPSMLELILSSGCQSANGKGLVTVLE" +
        "ATCAKLMNTRNQAVMIVWILLRALIPINMRDEQSPGQDPGEYAQGSQCVKGCSFLLIRIKDLIQHLSYRVSDLAINGGILFDHFILIFELEGSEKCKFGV" +
        "RPFIVEPIRVQANDGKIKAGGSVDDEFADQ";

    // BLAST+ 2.12.0 blastp -seg no -comp_based_stats 0 -dbsize 29887: the HSP (raw score 113, E 9.23e-9) is reported down to
    // -evalue 5e-4 and nothing at 2e-4, because the preliminary stage then extends this weak ungapped hit with the restricted
    // gapped alignment (blast_gapalign.c s_RestrictedGappedAlign), whose score stays below the cut-off.
    [TestCase(10.0, 1)]
    [TestCase(5e-4, 1)]
    [TestCase(2e-4, 0)]
    [TestCase(1e-6, 0)]
    public void Search_RestrictedPreliminaryAlignment_AsBlastp(double maxEValue, int expected)
    {
        var hits = BlastProteinSearch.Search(WeakQuery, [WeakSubject], new BlastProteinSearch.Options
        {
            MaxEValue = maxEValue,
            CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None,
            EffectiveDatabaseLength = 29887,
        });

        Assert.That(hits, Has.Count.EqualTo(expected));
        if (expected == 1)
        {
            Assert.That((hits[0].Score, hits[0].QueryStart, hits[0].QueryEnd, hits[0].SubjectStart, hits[0].SubjectEnd),
                Is.EqualTo((113, 0, 339, 0, 329)));
            Assert.That(hits[0].EValue, Is.EqualTo(9.23e-9).Within(0.005e-9));
        }
    }

    private const string LowComplexityQuery =
        "NGNQEPIVNREQQDKEYFLTELVIAENNGLDETEGSSTRTTRIVEEEDGNPRSNGANHAY" +
        "LGGDANTTTTTTTTTTTTTTTRYNINFGDEERTLAVTVAITLNLYSPNMDSH";

    private const string LowComplexitySubject =
        "NVNQRPRLNREQQDTSKLTEAVDLRNMGLDQPEGSATPIDRIVEEEDGNPALNGANETYL" +
        "VGYANTTTTTTTTTTTTTPTRYAVIESANIPFDLEQRNNDVTVAITLNSNMDSS";

    // BLAST+ 2.12.0 blastp -db -seg yes, -soft_masking false (default) / true, -comp_based_stats 0 and 2: with soft masking the
    // SEG segment (the poly-T run) is only left out of the lookup table, so it is scored in the alignment.
    [TestCase(false, BlastCompositionAdjustment.Mode.None, 218, 3.67e-29)]
    [TestCase(true, BlastCompositionAdjustment.Mode.None, 302, 6.53e-42)]
    [TestCase(false, BlastCompositionAdjustment.Mode.Conditional, 205, 3.08e-27)]
    [TestCase(true, BlastCompositionAdjustment.Mode.Conditional, 219, 2.30e-29)]
    public void Search_SoftMasking_AsBlastp(bool soft, BlastCompositionAdjustment.Mode mode, int score, double eValue)
    {
        var hits = BlastProteinSearch.Search(LowComplexityQuery, [LowComplexitySubject], new BlastProteinSearch.Options
        {
            SegFilterQuery = true,
            SoftMasking = soft,
            CompositionBasedStatistics = mode,
        });

        Assert.That(hits, Has.Count.EqualTo(1));
        Assert.That((hits[0].Score, hits[0].QueryStart, hits[0].QueryEnd, hits[0].SubjectStart, hits[0].SubjectEnd, hits[0].Identities),
            Is.EqualTo((score, 0, 110, 0, 112, 74)));
        Assert.That(hits[0].EValue, Is.EqualTo(eValue).Within(0.0051 * Math.Pow(10, Math.Floor(Math.Log10(eValue)))));
    }

    private const string TieQuery =
        "GGGGELSWSRGGAGSSWLIGVEPETGFSKNLGEWSDIGMCSYGTGGLGGVGGVGLGQFGDGCDGDAIRSGTRVG";

    private const string TieSubject =
        "FDSELIRAGHSRGQYGYLGTGQPQNFMNGGQGPMSKNVSGAHQPQFQLEEIQSDGQCGVLDGGEGGLKETIFTLDGGGKLGFEKGGPGGTNAATAGAHFN" +
        "LTAVMMGLGDTARDKGPGLGLGWNCVTGAGPQASHSGPGLIGVGDRQAGGGLLDPGGPCKGEGRGGCTSYAFFVGGDDEATARKWAAEVGHSQLPASGPF" +
        "NMGYTEYGTVGQGEDTVEGGGNSDKDGGFGDGFCGPSGGQTCGAADWGGFGGAGRPAEGVDGGGNAQAGDGTGGSSKEGLGAIGDQLGVDLSIDPVALVP" +
        "HGCHAGTGLGGCAMEGSDLMKGGHINRAKVPTYNFRLANLNGFNSAKIRYGGKALEGDFPGILTGEGPAVWVLQLEGSGPVTGKQDLVVVGEGCMGEETL" +
        "QENLPGGSMTKIGIAGILNGEQLNLGLSAPTDYQEWGKEDLEGGAQALLNHNGGLLIIRAMGGLQYYREGPQGDLGLNEKPGGTGACIFGSIDVGISGSI";

    // BLAST+ 2.12.0 blastp -db -seg no -comp_based_stats 0 -dbsize 22869 -use_sw_tback: successive Smith-Waterman alignments of a
    // subject with several preliminary HSPs; an equally scoring alignment inside another one is not reported.
    [Test]
    public void Search_SmithWatermanTraceback_AsBlastp()
    {
        var hits = BlastProteinSearch.Search(TieQuery, [TieSubject], new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None,
            EffectiveDatabaseLength = 22869,
            SmithWatermanTraceback = true,
        });

        Assert.That(hits.Select(h => (h.Score, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Identities, h.Columns)),
            Is.EqualTo(new[]
            {
                (52, 2, 65, 218, 275, 22, 68), (44, 1, 15, 75, 89, 7, 15), (33, 40, 64, 133, 161, 12, 29),
                (32, 30, 49, 47, 66, 8, 20), (31, 1, 62, 155, 214, 17, 64),
            }));
        Assert.That(hits[0].EValue, Is.EqualTo(0.013).Within(0.0005));
        Assert.That(hits[0].AlignedQuery.Replace("-", string.Empty), Is.EqualTo(TieQuery.Substring(2, 64)));
        Assert.That(hits[0].AlignedSubject.Replace("-", string.Empty), Is.EqualTo(TieSubject.Substring(218, 58)));
    }

    // blastp 2.12.0+ -seg no -comp_based_stats 0 -subject on this pair: nident 88, length 93. (Its score, 462, is not reproduced:
    // J and U are scored as X here, QUEUE request B18-1.)
    [Test]
    public void Search_Identities_CompareLettersAsBlastp()
    {
        const string common = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ";
        const string tail = "ACDEFGHIKLMNPQRSTVWY";
        var database = new BlastProteinSearch.Database([common + "OOWMKHHEDDYJOUCXA" + tail]);

        var hit = database.Search(common + "JJWMKHHEDDYOOUUXX" + tail, new BlastProteinSearch.Options
        {
            SegFilterQuery = false,
            CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None,
        }).Single();

        Assert.That((hit.Identities, hit.Columns), Is.EqualTo((88, 93)));
    }
}
