// ONCO-FUSION-001 — reference-implementation cross-checks (review campaign 2026-09, B23).
// Expected values below were produced by running the ORIGINAL tool code:
//   * Arriba (suhrig/arriba master, source/): is_in_frame() of annotate_protein_domains.cpp, and the expressions of
//     filter_marginal_read_through.cpp / filter_proximal_read_through.cpp / filter_min_support.cpp / common.hpp
//     (is_read_through, breakpoint_overlaps_both_genes), compiled with g++ and fed the vectors listed here;
//   * STAR-Fusion (STAR-Fusion/STAR-Fusion master, util/STAR-Fusion.filter) and FusionFilter util/promiscuity_filter.pl:
//     the Perl subs remove_fusions_with_insufficient_support, filter_promiscuous_low_pct_prom_dom,
//     filter_remaining_promiscuous_fusions, score_fusion executed with perl 5.38 on StarFusionPerlInput.

using System.Globalization;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;
using Frame = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionReadingFrame;
using Geometry = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionBreakpointGeometry;
using Dir = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointDirection;
using Site = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointSite;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectFusions_Reference_Tests
{
    #region Arriba is_in_frame (compiled original)

    private static readonly (string Peptide, Frame Expected)[] ArribaPeptides =
    {
        ("**HLNF|", Frame.Unknown),
        ("*Ctld*|", Frame.Unknown),
        ("*HhPpDEMl|kC", Frame.InFrame),
        ("*KGHnD|*Y*", Frame.StopCodon),
        ("*kmmatDM|PMD", Frame.InFrame),
        ("*|yNF", Frame.StopCodon),
        ("ATE|wpG", Frame.InFrame),
        ("AsGqdamDP|ScKNPL", Frame.InFrame),
        ("C*cnh|v", Frame.StopCodon),
        ("De|", Frame.Unknown),
        ("Dr|M", Frame.InFrame),
        ("FELKQK|n", Frame.OutOfFrame),
        ("F|LQS", Frame.InFrame),
        ("GlYrmwyQ|vwcWGT", Frame.InFrame),
        ("Hgawc|qySWN", Frame.InFrame),
        ("HlPA|pelP", Frame.InFrame),
        ("KY|*pADWKV", Frame.InFrame),
        ("Kcs*A|YWs", Frame.StopCodon),
        ("LG|pvY", Frame.InFrame),
        ("LmL|", Frame.Unknown),
        ("MCLNAfM|", Frame.Unknown),
        ("MDDpEPWfS|qecGn", Frame.InFrame),
        ("MMDLrAgM|pTwNRD", Frame.InFrame),
        ("MMe|k", Frame.OutOfFrame),
        ("MVwanlc|y", Frame.OutOfFrame),
        ("MatR|", Frame.Unknown),
        ("McKmCvmS|wM", Frame.InFrame),
        ("Mnq|SPyyV", Frame.InFrame),
        ("NWAmhD**|", Frame.Unknown),
        ("QlRRDwS|F", Frame.InFrame),
        ("QmYkeNAec|yGsrfE", Frame.InFrame),
        ("QmnlRKShA|lKYQYTS", Frame.InFrame),
        ("Qr|*pMPQQw", Frame.InFrame),
        ("Q|", Frame.Unknown),
        ("RYpATm|qC", Frame.InFrame),
        ("Snd|mTw", Frame.InFrame),
        ("TYELAHER|H", Frame.InFrame),
        ("YQKCmmT|g", Frame.OutOfFrame),
        ("YePhDl|ryWw", Frame.InFrame),
        ("YmH*|L", Frame.StopCodon),
        ("Y|w*lM", Frame.InFrame),
        ("a*EDm|*HdCLfG", Frame.InFrame),
        ("aHCMLeynV|", Frame.Unknown),
        ("cLv|YvwmMm", Frame.InFrame),
        ("cWK|*", Frame.OutOfFrame),
        ("cYan|swwae", Frame.OutOfFrame),
        ("dle|gwT*nEh", Frame.OutOfFrame),
        ("eyw|K", Frame.OutOfFrame),
        ("fESD*gQmS|g*g*ad", Frame.OutOfFrame),
        ("fF|StheHV", Frame.InFrame),
        ("fPHge|a*", Frame.OutOfFrame),
        ("fSMwPSdl|nEDdnr", Frame.InFrame),
        ("fYPNmF*|tqwKFn", Frame.StopCodon),
        ("gVd|DapQkg", Frame.InFrame),
        ("hSWNt|g", Frame.OutOfFrame),
        ("hsRDFW|", Frame.Unknown),
        ("h|Cqmladl", Frame.OutOfFrame),
        ("kwhhMCQ*|M", Frame.StopCodon),
        ("lGYRg*Nm|", Frame.Unknown),
        ("mGMvWWR|SQw", Frame.InFrame),
        ("mMmPD|K", Frame.InFrame),
        ("pYAe|hCNkSCQ", Frame.InFrame),
        ("qAkMhWE|D", Frame.InFrame),
        ("qaSGHyvM|Pwy", Frame.InFrame),
        ("sV|e", Frame.OutOfFrame),
        ("sl|C", Frame.OutOfFrame),
        ("tR|PvwM*m", Frame.InFrame),
        ("tk|mg", Frame.OutOfFrame),
        ("wMTycqM|LfhcD", Frame.InFrame),
        ("wmMnmQpR|", Frame.Unknown),
    };

    [Test]
    public void ClassifyFusionPeptide_MatchesCompiledArribaIsInFrame()
    {
        Assert.Multiple(() =>
        {
            foreach (var (peptide, expected) in ArribaPeptides)
            {
                Assert.That(OncologyAnalyzer.ClassifyFusionPeptide(peptide), Is.EqualTo(expected), peptide);
            }
        });
    }

    [TestCase(".", Frame.Unknown)]
    [TestCase("", Frame.Unknown)]
    [TestCase("MKV", Frame.Unknown)] // no junction: not produced by Arriba ('.' semantics)
    [TestCase("MKV|MKV", Frame.InFrame)]
    [TestCase("MKV*aaa|MKV", Frame.StopCodon)]
    [TestCase("ab|CD", Frame.OutOfFrame)]
    public void ClassifyFusionPeptide_DocumentedExamples(string peptide, Frame expected)
        => Assert.That(OncologyAnalyzer.ClassifyFusionPeptide(peptide), Is.EqualTo(expected));

    [Test]
    public void DetectFusions_PeptideTakesPrecedenceOverPhase()
    {
        // Phase says in-frame (300-0 mod 3 = 0) but Arriba's peptide has a stop before the junction.
        var c = new Candidate("A", "B", 2, 1, 0, 300, 0, LargeAnchorSupport: true, FusionPeptide: "MKV*aaa|MKV");
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { c })[0].ReadingFrame, Is.EqualTo(Frame.StopCodon));
    }

    [Test]
    public void DetectFusions_SiteRules_FollowArribaReadingFrameDefinition()
    {
        var utr5 = new Candidate("A", "B", 2, 1, 0, 300, 0, LargeAnchorSupport: true, Site5Prime: Site.FivePrimeUtr);
        var utr3Of5 = new Candidate("C", "D", 2, 1, 0, 300, 0, LargeAnchorSupport: true, Site5Prime: Site.ThreePrimeUtr);
        var utr3 = new Candidate("E", "F", 2, 1, 0, 300, 0, LargeAnchorSupport: true, Site3Prime: Site.ThreePrimeUtr);
        var calls = OncologyAnalyzer.DetectFusions(new[] { utr5, utr3Of5, utr3 }).ToDictionary(x => x.Gene5Prime);
        Assert.Multiple(() =>
        {
            Assert.That(calls["A"].ReadingFrame, Is.EqualTo(Frame.Unknown), "5' breakpoint not in coding region → '.'");
            Assert.That(calls["C"].ReadingFrame, Is.EqualTo(Frame.StopCodon), "5' breakpoint in 3'UTR → stop before junction");
            Assert.That(calls["E"].ReadingFrame, Is.EqualTo(Frame.OutOfFrame), "3' breakpoint in 3'UTR → no in-frame 3' residue");
        });
    }

    #endregion

    #region Arriba read-through rules (compiled original)

    private static readonly (string Contig1, string Contig2, int Bp1, int Bp2, int Dir1, int Dir2, long G1Start, long G1End,
        bool G1Fwd, bool G1Dummy, long G2Start, long G2End, bool G2Fwd, bool G2Dummy, int Split1, int Split2, int Discordant,
        int Cov1, int Cov2, bool IsReadThrough, bool Marginal, bool OverlapsBoth, bool FailsMinSupport2)[] ArribaGeometry =
    {
        ("chr1","chr1",195975,160827,1,1,30647L,106017L,false,false,160672L,223705L,true,false,3,5,5,314,331, false,false,true,false),
        ("chr1","chr1",13777,68530,1,0,11321L,15287L,true,false,68293L,139548L,true,false,3,0,5,42,233, true,false,false,false),
        ("chr1","chr1",45862,107585,1,0,43913L,82372L,true,false,107530L,181785L,false,false,6,5,0,108,106, true,false,false,false),
        ("chr1","chr1",67872,91346,1,0,4429L,68031L,false,false,91137L,145228L,true,false,0,0,3,248,89, true,true,false,false),
        ("chr1","chr1",184505,131883,0,1,45700L,121007L,true,false,131853L,192497L,true,true,1,3,6,307,327, false,false,true,false),
        ("chr1","chr1",58172,67874,1,0,38811L,53961L,true,false,55220L,76403L,false,false,4,2,2,317,231, true,true,true,false),
        ("chr1","chr1",88195,151214,1,0,9337L,88311L,true,false,118512L,195822L,false,false,1,5,3,246,308, true,true,false,false),
        ("chr1","chr1",31808,65067,1,0,6144L,63385L,true,false,64991L,80601L,true,false,1,1,3,285,333, true,false,false,false),
        ("chr1","chr1",87341,69987,1,0,41361L,53078L,true,true,69942L,99781L,true,false,3,2,5,374,352, true,true,true,false),
        ("chr1","chr1",130322,121830,0,0,35205L,113808L,true,false,121505L,200821L,true,false,0,3,4,187,376, false,false,true,false),
        ("chr1","chr1",17583,75363,0,0,3914L,22893L,false,false,73380L,120156L,true,false,4,0,4,35,40, false,false,false,false),
        ("chr1","chr1",78850,39708,0,1,6940L,24089L,false,false,39445L,96003L,false,false,5,0,3,398,313, false,false,true,false),
        ("chr1","chr1",89157,127077,1,0,44262L,110001L,false,false,125267L,128749L,false,false,1,5,3,385,101, true,false,false,false),
        ("chr1","chr1",67403,116593,1,0,15037L,67423L,false,false,80313L,158742L,true,false,1,6,3,194,319, true,true,false,false),
        ("chr1","chr1",167572,144540,1,0,35077L,101810L,false,false,144359L,187695L,false,false,5,1,3,231,96, true,true,true,false),
        ("chr1","chr1",69166,60086,0,0,2620L,39539L,true,false,53597L,74061L,true,true,3,4,5,17,90, false,false,true,false),
        ("chr1","chr1",53355,103179,1,0,15841L,53539L,true,false,103064L,150380L,false,false,4,6,6,174,236, true,true,false,false),
        ("chr1","chr1",56747,66733,0,0,22395L,51250L,true,false,56235L,74420L,true,true,2,4,3,392,139, false,false,true,false),
        ("chr2","chr1",34095,51507,1,0,32945L,38668L,false,false,51474L,61870L,true,false,5,0,6,112,223, false,false,false,false),
        ("chr1","chr1",62809,128342,1,1,35515L,110754L,true,false,128270L,203871L,false,false,4,0,4,1,308, false,false,false,false),
        ("chr2","chr1",26248,68884,0,0,25709L,31346L,false,false,65125L,72885L,true,false,1,2,3,242,267, false,false,false,false),
        ("chr1","chr1",38005,49215,1,0,21788L,38024L,true,false,49070L,106059L,false,false,3,5,4,61,260, true,true,false,false),
        ("chr1","chr1",52330,142923,0,1,41863L,76703L,false,false,122237L,150153L,true,false,4,4,6,68,118, false,false,false,false),
        ("chr1","chr1",62296,159152,1,0,49547L,97107L,false,false,154764L,180505L,false,false,0,3,6,214,277, true,false,false,false),
        ("chr1","chr1",59031,77614,1,0,47192L,65707L,true,false,77356L,132149L,true,false,1,6,0,245,53, true,false,false,false),
        ("chr1","chr1",9487,95041,1,0,2592L,9498L,false,false,57936L,132244L,true,false,5,3,0,390,48, true,true,false,false),
        ("chr1","chr1",75631,116632,1,0,22418L,75651L,false,false,104753L,162647L,false,false,1,4,1,47,261, true,false,false,false),
        ("chr1","chr1",110117,116218,1,0,2010L,46437L,false,false,103472L,116590L,true,false,5,2,6,220,390, true,true,true,false),
        ("chr1","chr1",89077,100580,1,1,12898L,68079L,true,false,80133L,106357L,false,false,4,1,4,38,198, false,false,true,false),
        ("chr1","chr1",65799,142644,1,0,34731L,101951L,true,false,142542L,172489L,false,true,2,2,2,173,280, true,false,false,false),
        ("chr1","chr1",104900,130809,1,0,36421L,104981L,true,false,130723L,200968L,false,false,2,4,3,305,158, true,true,false,false),
        ("chr2","chr1",163161,155188,1,0,24958L,96479L,false,true,113705L,179044L,false,false,3,0,4,369,162, false,false,true,false),
        ("chr1","chr1",29499,73247,1,0,5817L,37138L,false,false,63786L,128387L,true,false,4,3,3,59,103, true,false,false,false),
        ("chr2","chr1",34266,107230,0,0,4411L,53163L,true,false,86272L,108552L,false,false,6,1,2,374,64, false,false,false,false),
        ("chr1","chr1",64142,112551,1,0,16624L,81683L,false,false,87645L,155567L,false,false,5,1,5,19,320, true,false,false,false),
        ("chr1","chr1",8217,24503,1,0,4983L,8225L,false,false,24481L,60496L,true,false,2,3,3,180,106, true,true,false,false),
        ("chr1","chr1",70025,101136,0,0,23167L,70216L,true,false,101117L,120597L,true,false,6,1,3,333,188, false,false,false,false),
        ("chr1","chr1",102868,82741,0,1,39049L,53765L,true,false,82543L,127030L,true,false,5,2,3,370,390, false,false,true,false),
        ("chr1","chr1",67611,127158,1,0,46480L,91464L,true,false,108505L,129237L,false,false,2,3,2,112,203, true,false,false,false),
        ("chr2","chr1",99627,145358,1,0,48827L,118481L,false,false,133253L,146300L,false,false,4,1,1,44,387, false,false,false,false),
        ("chr1","chr1",58482,121389,1,0,30777L,69667L,true,false,121372L,126285L,true,false,0,2,0,12,323, true,false,false,false),
        ("chr2","chr1",56753,69744,0,0,43830L,64688L,true,false,69574L,126893L,true,false,0,5,4,22,209, false,false,false,false),
        ("chr2","chr1",91231,146896,0,0,44695L,92460L,false,false,146895L,149402L,true,false,1,5,3,349,84, false,false,false,false),
        ("chr1","chr1",50786,74908,1,1,22029L,50815L,false,false,74829L,132527L,false,false,0,4,3,17,159, false,false,false,false),
        ("chr1","chr1",35954,46852,0,0,8122L,36025L,true,false,46619L,95715L,true,false,4,3,6,132,247, false,false,false,false),
        ("chr1","chr1",74187,166450,1,1,27385L,74221L,true,false,115991L,189733L,false,true,1,0,6,240,189, false,false,false,false),
        ("chr1","chr1",64676,110190,1,0,30492L,64808L,true,false,110054L,167292L,false,false,0,1,6,75,64, true,false,false,false),
        ("chr1","chr1",44846,137009,0,0,6401L,54502L,true,false,70691L,141890L,false,false,0,6,6,224,105, false,false,false,false),
        ("chr1","chr1",76621,163475,1,0,3439L,76659L,false,false,102235L,173135L,true,false,0,5,3,345,235, true,true,false,false),
        ("chr1","chr1",67893,109268,0,0,49931L,67907L,true,false,109263L,169630L,false,false,5,3,4,382,151, false,false,false,false),
        ("chr1","chr1",44698,111462,1,1,23111L,76517L,false,false,111427L,124820L,true,false,0,1,4,47,66, false,false,false,false),
        ("chr1","chr1",70898,81225,0,0,45413L,70906L,false,false,81194L,108512L,true,false,4,1,5,104,391, false,false,false,false),
        ("chr1","chr1",62448,93575,0,0,10697L,63283L,false,false,93420L,138858L,true,false,5,3,0,284,192, false,false,false,false),
        ("chr1","chr1",116484,137146,1,0,14427L,83190L,true,false,103497L,143963L,true,true,5,1,6,41,68, true,false,true,false),
        ("chr1","chr1",155258,118016,1,0,17030L,81667L,false,false,117947L,174669L,false,false,5,6,2,306,73, true,true,true,false),
        ("chr1","chr1",72094,29050,1,0,9038L,11535L,true,false,28947L,78609L,false,false,5,3,4,302,326, true,true,true,false),
        ("chr1","chr1",52427,36694,1,1,2071L,24852L,false,true,36428L,92430L,true,false,5,5,6,73,205, false,false,true,false),
        ("chr2","chr1",41201,123578,1,1,33607L,49044L,false,false,78340L,125618L,false,false,4,2,4,265,220, false,false,false,false),
        ("chr1","chr1",60559,54380,0,0,28548L,33721L,false,false,53237L,62404L,false,false,0,3,5,52,268, false,false,true,false),
        ("chr1","chr1",38184,108891,1,1,16672L,90103L,true,true,108676L,162518L,true,false,0,4,4,231,-1, false,false,false,false),
    };

    [Test]
    public void ReadThroughRules_MatchCompiledArribaSource()
    {
        Assert.Multiple(() =>
        {
            foreach (var v in ArribaGeometry)
            {
                var g = new Geometry(v.Contig1, v.Bp1, (Dir)v.Dir1, v.G1Start, v.G1End, v.G1Fwd,
                    v.Contig2, v.Bp2, (Dir)v.Dir2, v.G2Start, v.G2End, v.G2Fwd, v.Cov1, v.Cov2, v.G1Dummy, v.G2Dummy);
                int supporting = v.Split1 + v.Split2 + v.Discordant;
                string label = v.ToString();
                Assert.That(g.IsReadThrough, Is.EqualTo(v.IsReadThrough), "is_read_through " + label);
                Assert.That(g.BreakpointOverlapsBothGenes, Is.EqualTo(v.OverlapsBoth), "overlaps_both " + label);
                Assert.That(OncologyAnalyzer.IsMarginalReadThrough(g, supporting), Is.EqualTo(v.Marginal), "marginal " + label);
                var cand = new Candidate("A", "B", v.Split1, v.Split2, v.Discordant, Geometry: g);
                Assert.That(!OncologyAnalyzer.PassesArribaMinSupport(cand, 2), Is.EqualTo(v.FailsMinSupport2), "min_support " + label);
            }
        });
    }

    private static readonly (bool Split, bool SameStrand, bool SameContig, long FwdEnd, long RevStart, long FwdGeneEnd,
        long RevGeneStart, int Distance, bool Expected)[] ProximalVectors =
    {
        (true,false,true,155244L,171130L,146517L,145234L,10000,false),
        (true,false,true,469303L,498696L,494672L,507067L,10000,false),
        (false,true,true,24059L,44027L,24234L,35283L,10000,false),
        (false,false,true,75092L,105966L,100477L,134738L,10000,true),
        (true,true,true,102500L,123101L,93764L,134741L,1000,false),
        (false,false,true,293512L,306650L,316117L,283603L,10000,true),
        (true,true,true,380516L,400927L,382466L,416536L,10000,false),
        (false,false,true,217669L,222745L,205576L,239310L,1000,false),
        (false,false,true,103004L,120529L,100914L,114942L,1000,false),
        (false,true,true,274940L,282426L,298654L,267233L,10000,false),
        (true,false,false,69491L,75288L,84113L,50125L,1000,false),
        (false,true,true,475736L,478607L,483487L,501246L,1000,false),
        (true,false,true,45699L,56380L,37451L,44671L,1000,false),
        (false,false,true,287364L,289153L,308121L,289406L,1000,true),
        (true,false,true,201699L,201773L,185895L,208211L,1000,false),
        (true,true,true,476938L,500406L,490802L,489506L,1000,false),
        (false,false,true,433622L,467634L,453473L,466179L,10000,false),
        (true,false,true,350454L,379218L,362508L,384880L,10000,false),
        (true,true,true,447025L,484941L,440296L,494054L,1000,false),
        (true,false,true,27533L,64961L,17482L,74826L,10000,false),
        (true,true,true,319057L,351469L,301084L,326222L,10000,true),
        (false,false,true,475689L,487268L,476071L,485144L,10000,true),
        (true,true,true,364719L,385220L,387321L,408996L,1000,true),
        (true,false,true,89967L,114696L,102529L,129959L,1000,false),
        (true,false,true,435644L,474595L,442555L,475190L,10000,false),
        (false,false,false,366295L,380373L,395801L,400263L,1000,false),
        (true,false,true,70538L,79913L,66307L,76773L,1000,false),
        (true,true,false,74211L,80102L,82027L,55114L,10000,false),
        (true,true,true,356439L,371404L,372607L,397460L,10000,true),
        (false,false,true,219330L,249478L,219567L,241566L,1000,false),
        (false,true,true,114464L,116964L,142792L,109456L,1000,false),
        (false,true,false,364214L,402823L,358194L,397800L,10000,false),
        (false,true,true,409649L,412776L,405802L,394809L,1000,false),
        (true,false,false,421607L,432246L,415661L,441166L,10000,false),
        (true,true,false,398248L,418368L,419316L,432879L,10000,false),
        (false,true,false,452316L,484138L,437085L,457228L,1000,false),
        (true,false,true,144963L,168640L,173565L,155832L,1000,false),
        (false,true,true,206023L,243106L,209687L,216857L,10000,false),
        (false,false,true,381720L,405195L,363056L,396303L,10000,false),
        (true,true,true,235895L,241245L,249927L,255103L,10000,true),
        (false,true,true,158459L,184178L,150761L,164065L,1000,false),
        (false,false,true,312156L,320420L,319070L,318210L,10000,true),
        (true,true,false,285205L,294018L,308863L,288724L,10000,false),
        (true,true,false,461435L,474757L,450392L,470087L,1000,false),
        (false,false,true,454018L,477223L,458296L,469830L,1000,false),
        (false,false,false,113117L,122211L,130206L,92955L,1000,false),
        (false,true,true,156286L,160570L,160808L,145944L,1000,false),
        (true,false,false,136096L,141887L,148399L,115826L,10000,false),
        (true,true,true,200988L,222395L,195512L,202788L,10000,true),
        (false,true,true,105863L,136907L,119970L,113004L,1000,false),
    };

    [Test]
    public void IsProximalReadThroughFragment_MatchesCompiledArribaSource()
    {
        Assert.Multiple(() =>
        {
            foreach (var v in ProximalVectors)
            {
                Assert.That(OncologyAnalyzer.IsProximalReadThroughFragment(v.Split, v.SameStrand, v.SameContig, v.FwdEnd,
                    v.RevStart, v.FwdGeneEnd, v.RevGeneStart, v.Distance), Is.EqualTo(v.Expected), v.ToString());
            }
        });
    }

    [Test]
    public void DetectFusions_ArribaFilters_DropMarginalReadThroughAndLowSupport()
    {
        // Read-through deletion between neighbours: donor at the very end of gene1, acceptor at the very start of gene2,
        // 3 supporting reads vs coverage 500 (3 < 0.07 * 500) → marginal_read_through discards it.
        var g = new Geometry("chr1", 9_995, Dir.Downstream, 0, 10_000, true, "chr1", 20_005, Dir.Upstream, 20_000, 30_000, true, 500, 500);
        Assert.That(OncologyAnalyzer.IsMarginalReadThrough(g, 3), Is.True);
        var marginal = new Candidate("G1", "G2", 2, 1, 0, Geometry: g, LargeAnchorSupport: true);
        var solid = new Candidate("X", "Y", 2, 1, 0, LargeAnchorSupport: true);
        var options = new OncologyAnalyzer.FusionFilterOptions(ApplyArribaMarginalReadThrough: true, ArribaMinSupport: 2);
        var calls = OncologyAnalyzer.DetectFusions(new[] { marginal, solid }, null, options);
        Assert.That(calls.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "X" }));
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { marginal }, null, null)[0].IsReadThrough, Is.True);
        // Arriba -S 2: one read in total fails; a breakpoint inside the other gene demands >= S split reads alone.
        Assert.That(OncologyAnalyzer.PassesArribaMinSupport(new Candidate("A", "B", 0, 1, 0)), Is.False);
        Assert.That(OncologyAnalyzer.PassesArribaMinSupport(new Candidate("A", "B", 0, 1, 1)), Is.True);
    }

    #endregion

    #region STAR-Fusion cascade (Perl originals)

    private static readonly (string A, string B, int J, int S, bool NonRef)[] StarFusionPerlInput =
    {
        ("HUB","P0",4,4,true),
        ("HUB","P1",2,8,false),
        ("HUB","P2",6,7,false),
        ("HUB","P3",5,0,false),
        ("HUB","P4",0,5,false),
        ("HUB","P5",6,3,false),
        ("HUB","P6",4,1,true),
        ("HUB","P7",1,0,true),
        ("HUB","P8",1,6,false),
        ("HUB","P9",1,6,false),
        ("HUB","P10",6,1,false),
        ("HUB","P11",4,7,false),
        ("HUB","P12",1,0,false),
        ("HUB","P99",40,30,false),
        ("G6","G12",1,2,false),
        ("G9","G5",1,8,true),
        ("G6","G2",5,3,false),
        ("G9","G0",2,6,false),
        ("G4","EXC2",0,5,false),
        ("G10","G2",3,7,true),
        ("G5","G0",2,0,true),
        ("G11","G13",3,0,true),
        ("G13","G5",3,0,false),
        ("G1","G11",1,3,false),
        ("G7","EXC1",3,5,true),
        ("G11","EXC1",4,4,false),
        ("G3","G9",5,5,false),
        ("G1","G6",0,3,false),
        ("G2","G4",5,5,false),
        ("G5","G12",0,2,true),
        ("G9","G7",1,0,false),
        ("G12","G0",1,5,false),
        ("EXC1","G10",3,2,false),
        ("G1","G12",3,5,false),
        ("G4","G11",4,2,true),
        ("G13","G1",1,6,false),
        ("G4","G0",3,4,false),
        ("EXC1","EXC2",4,2,true),
        ("G8","G4",3,6,false),
        ("G3","G6",4,2,true),
        ("EXC2","G13",2,2,false),
        ("G11","G8",5,4,false),
        ("G8","G12",5,4,false),
        ("G8","G5",5,4,false),
        ("G9","G13",4,5,false),
        ("G8","G10",2,6,false),
        ("G6","G13",2,7,false),
        ("G2","G11",5,6,false),
        ("G13","G4",4,8,true),
        ("EXC1","G9",5,2,false),
        ("G5","G10",5,0,false),
        ("G7","G2",0,2,false),
        ("G2","G9",1,3,true),
        ("G11","G0",2,6,false),
        ("G1","G8",4,4,false),
        ("G9","G8",4,5,true),
        ("G11","G7",1,2,true),
        ("G12","G9",3,3,false),
        ("G2","G5",5,0,false),
        ("G3","G5",4,8,false),
    };
    private static readonly (int MinJ, int MinSum, int MinSpan, int MaxProm, int MinPct, string[] Expected)[] StarFusionPerlExpected =
    {
        (1, 2, 5, 10, 20, new[] { "EXC1-EXC2=9", "EXC1-G10=14", "EXC1-G9=22", "EXC2-G13=10", "G1-G11=7", "G1-G12=17", "G1-G8=20", "G10-G2=9.5", "G11-EXC1=20", "G11-G0=14", "G11-G13=6", "G11-G8=24", "G12-G0=9", "G12-G9=15", "G13-G1=10", "G13-G4=12", "G13-G5=12", "G2-G11=26", "G2-G4=25", "G2-G5=20", "G3-G5=24", "G3-G6=9", "G3-G9=25", "G4-G0=16", "G4-G11=9", "G5-G10=20", "G6-G12=6", "G6-G13=15", "G6-G2=23", "G7-EXC1=8.5", "G8-G10=14", "G8-G12=24", "G8-G4=18", "G8-G5=24", "G9-G0=14", "G9-G13=21", "G9-G8=10.5", "HUB-P99=190" }),
        (0, 2, 5, 10, 20, new[] { "EXC1-EXC2=9", "EXC1-G10=14", "EXC1-G9=22", "EXC2-G13=10", "G1-G11=7", "G1-G12=17", "G1-G8=20", "G10-G2=9.5", "G11-EXC1=20", "G11-G0=14", "G11-G13=6", "G11-G8=24", "G12-G0=9", "G12-G9=15", "G13-G1=10", "G13-G4=12", "G13-G5=12", "G2-G11=26", "G2-G4=25", "G2-G5=20", "G3-G5=24", "G3-G6=9", "G3-G9=25", "G4-EXC2=5", "G4-G0=16", "G4-G11=9", "G5-G10=20", "G6-G12=6", "G6-G13=15", "G6-G2=23", "G7-EXC1=8.5", "G8-G10=14", "G8-G12=24", "G8-G4=18", "G8-G5=24", "G9-G0=14", "G9-G13=21", "G9-G8=10.5", "HUB-P99=190" }),
        (0, 1, 1, 3, 20, new[] { "HUB-P99=190" }),
    };

    [Test]
    public void DetectFusions_MatchesStarFusionPerlFilterCascade()
    {
        var candidates = StarFusionPerlInput.Select(r =>
        {
            // split reads all on the 5' side (J = split5); discordant = S.
            // The Perl run of this oracle predates the fifth rule (require_LDAS): all candidates carry LDAS = YES so it never fires.
            return new Candidate(r.A, r.B, r.J, 0, r.S, NonReferenceSplice: r.NonRef, LargeAnchorSupport: true);
        }).ToArray();

        Assert.Multiple(() =>
        {
            foreach (var e in StarFusionPerlExpected)
            {
                var thresholds = new OncologyAnalyzer.FusionDetectionThresholds(e.MinJ, e.MinSum, e.MinSpan);
                var options = new OncologyAnalyzer.FusionFilterOptions(
                    MaxPromiscuity: e.MaxProm, MinPctDominantPromiscuity: e.MinPct,
                    JunctionReadsException: n => n == "EXC1--EXC2");
                var actual = OncologyAnalyzer.DetectFusions(candidates, thresholds, options)
                    .Select(c => c.Gene5Prime + "-" + c.Gene3Prime + "=" + c.Score.ToString(CultureInfo.InvariantCulture))
                    .OrderBy(x => x, StringComparer.Ordinal).ToArray();
                Assert.That(actual, Is.EqualTo(e.Expected.OrderBy(x => x, StringComparer.Ordinal).ToArray()),
                    $"min_J={e.MinJ} min_sum={e.MinSum} min_span={e.MinSpan} max_prom={e.MaxProm}");
            }
        });
    }

    [Test]
    public void DetectFusions_OrderedByStarFusionScore_NotTotalSupport()
    {
        // J*4+S: A-B (J=2,S=0) = 8 beats C-D (J=1,S=6) = 10? no: 10 > 8, while totals are 2 vs 7 — and E-F (J=3,S=0)=12
        // has total 3 < 7 yet ranks first.
        var calls = OncologyAnalyzer.DetectFusions(new[]
        {
            new Candidate("A", "B", 2, 0, 0, LargeAnchorSupport: true), new Candidate("C", "D", 1, 0, 6), new Candidate("E", "F", 3, 0, 0, LargeAnchorSupport: true),
        });
        Assert.That(calls.Select(c => c.Gene5Prime + c.Gene3Prime), Is.EqualTo(new[] { "EF", "CD", "AB" }));
        Assert.That(calls.Select(c => c.Score), Is.EqualTo(new[] { 12.0, 10.0, 8.0 }));
    }

    [Test]
    public void DetectFusions_NonReferenceSplice_NeedsThreeJunctionReads_AndHalvesScore()
    {
        var weak = new Candidate("A", "B", 2, 0, 5, NonReferenceSplice: true);   // J=2 < 3 → dropped (MIN_NOVEL_JUNCTION_SUPPORT)
        var strong = new Candidate("C", "D", 3, 0, 1, NonReferenceSplice: true); // score (12+1)*0.5
        var calls = OncologyAnalyzer.DetectFusions(new[] { weak, strong });
        Assert.That(calls, Has.Count.EqualTo(1));
        Assert.That(calls[0].Score, Is.EqualTo(6.5));
    }

    [Test]
    public void DetectFusions_Ffpm_FollowsStarFusionRoundedTerms()
    {
        // perl: sprintf("%.4f",1/3e6*1e6)+sprintf("%.4f",1/3e6*1e6) = 0.6666 (not 0.66667); 3/2e6 + 2/2e6 -> 1.5 + 1.0 = 2.5.
        var calls = OncologyAnalyzer.DetectFusions(new[] { new Candidate("A", "B", 1, 0, 1) }, null,
            new OncologyAnalyzer.FusionFilterOptions(TotalRnaSeqFragments: 3_000_000));
        Assert.That(calls[0].Ffpm, Is.EqualTo(0.6666).Within(1e-12));
        var c2 = OncologyAnalyzer.DetectFusions(new[] { new Candidate("A", "B", 3, 0, 2) }, null,
            new OncologyAnalyzer.FusionFilterOptions(TotalRnaSeqFragments: 2_000_000));
        Assert.That(c2[0].Ffpm, Is.EqualTo(2.5).Within(1e-12));
        // J=1,S=0 over 30M fragments gives FFPM 0.0333 < min_FFPM 0.1 → filtered (also needs sum>=2: use J=2).
        var low = OncologyAnalyzer.DetectFusions(new[] { new Candidate("A", "B", 2, 0, 0, LargeAnchorSupport: true) }, null,
            new OncologyAnalyzer.FusionFilterOptions(TotalRnaSeqFragments: 30_000_000));
        Assert.That(low, Is.Empty, "FFPM 0.0667 < 0.1");
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { new Candidate("A", "B", 2, 0, 0, LargeAnchorSupport: true) }).Count, Is.EqualTo(1),
            "FFPM is evaluated only when the fragment total is known");
    }

    [Test]
    public void DetectFusions_ParalogOracle_RemovesPair()
    {
        var options = new OncologyAnalyzer.FusionFilterOptions(ArePartnersParalogs: (a, b) => a == "HOXA9" && b == "HOXD9");
        var calls = OncologyAnalyzer.DetectFusions(
            new[] { new Candidate("HOXA9", "HOXD9", 4, 0, 4), new Candidate("NUP98", "HOXA9", 4, 0, 4) }, null, options);
        Assert.That(calls.Select(c => c.Gene3Prime), Is.EqualTo(new[] { "HOXA9" }));
    }

    [Test]
    public void DetectFusions_PromiscuityLociReassessment_RescuesGeneWithClusteredPartners()
    {
        // 12 partners > max_promiscuity (10) but all within one 100 kb locus (int(midpoint/1e5) identical) → 1 locus → kept.
        var candidates = Enumerable.Range(0, 12).Select(i => new Candidate("HUB", "P" + i, 3, 0, 3)).ToArray();
        Assert.That(OncologyAnalyzer.DetectFusions(candidates), Is.Empty, "plain partner count 12 > 10");
        var options = new OncologyAnalyzer.FusionFilterOptions(
            GeneSpanLookup: g => g == "HUB" ? new OncologyAnalyzer.GeneSpan("chr1", 1, 2) : new OncologyAnalyzer.GeneSpan("chr5", 10_000 + g.Length, 20_000));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, options), Has.Count.EqualTo(12));
    }

    // Gene_overlap_check.pm: `my $struct = $GENE_TO_SPAN_INFO{$gene_id} or confess "Error, no gene span info stored for gene $gene_id"`. The Perl run ends there; counting the known genes only would let a
    // promiscuous gene pass. HUB has 15 partners on 15 loci.
    [TestCase(0, TestName = "DetectFusions_PromiscuityLoci_NoSpanStored_Throws")]
    [TestCase(10, TestName = "DetectFusions_PromiscuityLoci_FiveOfFifteenSpansMissing_Throws")]
    public void DetectFusions_PromiscuityLoci_MissingSpan_Throws(int stored)
    {
        var candidates = Enumerable.Range(0, 15).Select(i => new Candidate("HUB", "P" + i, 3, 0, 3)).ToArray();
        OncologyAnalyzer.GeneSpan? Span(string gene, int known) =>
            int.TryParse(gene.AsSpan(1), out int n) && n < known ? new OncologyAnalyzer.GeneSpan("chr" + (n + 1), 1, 1000) : null;
        var complete = new OncologyAnalyzer.FusionFilterOptions(GeneSpanLookup: g => Span(g, 15));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, complete), Is.Empty, "15 loci > 10");

        var incomplete = new OncologyAnalyzer.FusionFilterOptions(GeneSpanLookup: g => Span(g, stored));
        ArgumentException? error = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.DetectFusions(candidates, null, incomplete));
        Assert.That(error!.Message, Does.Contain("'P" + stored + "'"), "the message names the gene");
        Assert.That(OncologyAnalyzer.DetectFusions(candidates.Take(10), null, incomplete), Has.Count.EqualTo(10), "10 partners: no span is needed");
    }

    [Test]
    public void DetectFusions_ParalogOfAlternatePartner_MissingSpan_Throws()
    {
        // A--B, then A--C with B~C: whether A--C is removed depends on the overlap of B and C (are_genes_overlapping, same confess).
        var candidates = new[] { new Candidate("A", "B", 5, 0, 5), new Candidate("A", "C", 3, 0, 3) };
        var spans = new Dictionary<string, OncologyAnalyzer.GeneSpan> { ["B"] = new("chr1", 1, 100) };
        OncologyAnalyzer.FusionFilterOptions Options(string similar, Func<string, OncologyAnalyzer.GeneSpan?> lookup)
            => new(ArePartnersParalogs: (a, b) => a == "B" && b == similar, GeneSpanLookup: lookup);

        ArgumentException? error = Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.DetectFusions(candidates, null, Options("C", g => spans.TryGetValue(g, out var s) ? s : null)));
        Assert.That(error!.Message, Does.Contain("'C'"));
        // Dictionary.GetValueOrDefault yields default(GeneSpan), not null: a span without a chromosome is no span either.
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.DetectFusions(candidates, null, Options("C", g => spans.GetValueOrDefault(g))));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, Options("X", g => null)), Has.Count.EqualTo(2), "no similar partner: no span is needed");
    }

    // Perl adds the counts as doubles; an int sum that wraps to a negative number would drop the best-supported fusion of the sample without a word.
    [TestCase(int.MaxValue, 1, 5)]
    [TestCase(2_000_000_000, 1, 1_000_000_000)]
    [TestCase(int.MaxValue, 0, 1)]
    public void DetectFusions_CountsBeyondInt32_Throw(int split5, int split3, int mates)
    {
        var candidate = new Candidate("A", "B", split5, split3, mates, LargeAnchorSupport: true);
        ArgumentException? error = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.DetectFusions(new[] { candidate }));
        Assert.That(error!.Message, Does.Contain("A--B"));
        Assert.Throws<OverflowException>(() => OncologyAnalyzer.ComputeTotalSupport(candidate));
        Assert.That(OncologyAnalyzer.PassesArribaMinSupport(candidate), Is.True);
    }

    [Test]
    public void DetectFusions_LargestRepresentableCounts_AreReported()
    {
        var call = OncologyAnalyzer.DetectFusions(new[] { new Candidate("A", "B", int.MaxValue - 3, 1, 2) }).Single();
        Assert.That((call.JunctionReads, call.DiscordantMates, call.TotalSupport), Is.EqualTo((int.MaxValue - 2, 2, int.MaxValue)));
        Assert.That(call.Score, Is.EqualTo(4.0 * (int.MaxValue - 2) + 2));
    }

    [Test]
    public void DetectFusions_DefaultOfTheOptions_IsADefaultRun()
    {
        var candidates = new[] { new Candidate("A", "B", 3, 0, 3), new Candidate("C", "D", 1, 0, 0, LargeAnchorSupport: true), new Candidate("E", "F", 3, 0, 0) };
        var expected = OncologyAnalyzer.DetectFusions(candidates);
        Assert.That(expected.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "A" }));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, default(OncologyAnalyzer.FusionFilterOptions)), Is.EqualTo(expected), "default(T): max_promiscuity 0 would remove every fusion");
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, new OncologyAnalyzer.FusionFilterOptions()), Is.EqualTo(expected), "new()");
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, null, default(OncologyAnalyzer.FusionFilterOptions) with { RequireLdas = true }), Is.Empty,
            "any field set: the values are used as they are (max_promiscuity = 0)");
    }

    [Test]
    public void DetectFusions_DefaultOfTheThresholds_MeansNoMinimum()
    {
        // Same rows through the original remove_fusions_with_insufficient_support (perl 5.38.2) with min_J = min_sum = min_spanning_only = 0 and --require_LDAS 1: only E--F (S = 0, no LDAS) is removed.
        var candidates = new[]
        {
            new Candidate("A", "B", 1, 0, 0, LargeAnchorSupport: true), new Candidate("C", "D", 0, 0, 1), new Candidate("E", "F", 3, 0, 0), new Candidate("G", "H", 0, 0, 0, LargeAnchorSupport: true)
        };
        var calls = OncologyAnalyzer.DetectFusions(candidates, default(OncologyAnalyzer.FusionDetectionThresholds));
        Assert.That(calls.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "A", "C", "G" }));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds(0, 0, 0)), Is.EqualTo(calls));
        Assert.That(OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds()), Is.EqualTo(OncologyAnalyzer.DetectFusions(candidates)), "new() = STAR-Fusion defaults");
    }

    #endregion

    #region STAR-Fusion LDAS rule, built-in junction exception, per-breakpoint selection and sort order (Perl originals, A1-1/A1-2/A1-5)

    // Produced by executing the ORIGINAL Perl subs remove_fusions_with_insufficient_support, score_fusion,
    // select_highest_scoring_fusion_per_breakpoint and sort_fusions (extracted verbatim from STAR-Fusion.filter, perl 5.38.2),
    // with the real CTAT AnnotFilterRule.pm (md5 cdc56bb7237c33e40e3dd6a938d9bb80) providing fusion_has_junction_reads_exception.
    // Pipeline: sort_fusions -> remove_fusions_with_insufficient_support -> [select_highest_scoring_fusion_per_breakpoint] -> sort_fusions.
    // Row: fusion name, non-reference splice, J, S, LeftBreakpoint, RightBreakpoint, LargeAnchorSupport (null = column absent/undef).
    private static readonly (string Name, bool NonRef, int J, int S, string Left, string Right, bool? Ldas)[][] PerlPipelineRows =
    {
        new (string, bool, int, int, string, string, bool?)[]
        {
            ("CRLF2--IGH", false, 0, 0, "chr1:100:-", "chr2:70:-", true),
            ("CRLF2--E", true, 3, 0, "chr10:5:+", "chr2:70:-", null),
            ("A--B", true, 0, 2, "chr1:100:+", "chrX:9:+", false),
            ("P2RY8--C", false, 2, 0, "chrX:9:+", "chrX:9:+", true),
            ("CRLF2--IGHV1", false, 0, 7, "chr2:70:-", "chr10:5:+", true),
            ("CRLF2--G", true, 2, 0, "chr1:100:+", "chr1:100:+", null),
            ("KMT2A--IGHV1", false, 0, 0, "chr2:70:-", "chr1:100:-", null),
            ("CRLF2--H", true, 1, 5, "chr2:7:+", "chr1:100:-", false),
            ("E--KMT2A", false, 1, 5, "chr2:70:-", "chr1:100:+", false),
            ("CRLF2--E", false, 0, 7, "chrX:9:+", "chr1:100:+", true),
            ("P2RY8--A", false, 6, 0, "chr1:100:-", "chr2:70:-", true),
            ("CRLF2--P2RY8", false, 3, 5, "chr2:7:+", "chr2:70:-", true),
            ("G--H", false, 0, 7, "chr1:100:-", "chr2:7:+", null),
            ("KMT2A--IGH", true, 1, 0, "chrX:9:+", "chr2:7:+", null),
            ("P2RY8--IGH", false, 2, 2, "chr2:70:-", "chr1:100:-", true),
            ("IGH--CRLF2", false, 3, 0, "chr1:100:-", "chrX:9:+", null),
            ("BCR--E", false, 0, 2, "chrX:9:+", "chr1:100:-", true),
            ("F--D", false, 6, 5, "chr1:100:+", "chrX:9:+", false),
            ("G--CRLF2", false, 4, 0, "chr10:5:+", "chrX:9:+", null),
            ("C--D", false, 1, 1, "chr2:70:-", "chr2:70:-", false),
            ("F--P2RY8", false, 1, 0, "chr2:70:-", "chr1:100:-", false),
            ("IGH--CRLF2", false, 4, 5, "chr2:7:+", "chr1:100:-", true),
            ("B--E", false, 2, 1, "chr2:70:-", "chr2:7:+", true),
            ("E--IGHV1", true, 0, 1, "chr2:70:-", "chr1:100:-", false),
            ("IGH--CRLF2X", false, 0, 0, "chr10:5:+", "chr10:5:+", null),
            ("ABL1--A", false, 6, 0, "chr2:7:+", "chr1:100:+", true),
            ("F--E", false, 0, 0, "chrX:9:+", "chr1:100:+", false),
            ("IGHV1--ABL1", false, 1, 0, "chr2:70:-", "chr10:5:+", true),
            ("D--C", false, 2, 0, "chrX:9:+", "chr1:100:+", null),
            ("CRLF2--G", true, 6, 0, "chr2:7:+", "chr1:100:-", true),
            ("IGH--F", false, 6, 0, "chr1:100:-", "chr10:5:+", false),
            ("IGHV1--CRLF2", false, 1, 1, "chr10:5:+", "chr1:100:+", true),
            ("D--H", false, 1, 0, "chr10:5:+", "chr1:100:+", false),
            ("BCR--F", false, 3, 0, "chr10:5:+", "chrX:9:+", false),
            ("A--F", false, 2, 0, "chr2:70:-", "chr1:100:+", null),
            ("CRLF2--IGHV1", false, 4, 0, "chr10:5:+", "chrX:9:+", true),
            ("A--H", false, 1, 0, "chrX:9:+", "chr2:7:+", true),
            ("ABL1--C", false, 1, 0, "chr2:70:-", "chr2:70:-", true),
            ("P2RY8--F", false, 0, 0, "chr1:100:-", "chr1:100:+", null),
            ("E--IGHV1", true, 1, 1, "chr10:5:+", "chr2:70:-", null),
        },
        new (string, bool, int, int, string, string, bool?)[]
        {
            ("G--ABL1", false, 3, 1, "chr1:100:-", "chr1:100:-", false),
            ("KMT2A--E", true, 0, 7, "chrX:9:+", "chr1:100:+", true),
            ("XIGH--CRLF2", true, 2, 0, "chr2:70:-", "chrX:9:+", false),
            ("D--C", false, 3, 0, "chr1:100:+", "chr2:7:+", false),
            ("A--KMT2A", false, 1, 0, "chr1:100:+", "chr1:100:-", null),
            ("A--D", true, 3, 5, "chrX:9:+", "chr2:7:+", true),
            ("KMT2A--E", false, 6, 0, "chr1:100:-", "chr1:100:+", false),
            ("BCR--H", true, 6, 0, "chr1:100:-", "chr2:70:-", false),
            ("G--KMT2A", false, 1, 7, "chr1:100:-", "chr2:70:-", true),
            ("CRLF2--IGHV1", true, 1, 2, "chr2:70:-", "chr1:100:+", null),
            ("IGHV1--B", false, 0, 1, "chrX:9:+", "chr2:7:+", null),
            ("IGH--CRLF2X", false, 0, 0, "chrX:9:+", "chr1:100:+", true),
            ("XIGH--CRLF2", true, 1, 3, "chr2:70:-", "chr2:7:+", false),
            ("CRLF2--IGH", false, 4, 2, "chr2:70:-", "chrX:9:+", true),
            ("D--B", false, 0, 0, "chr1:100:-", "chrX:9:+", null),
            ("G--A", false, 0, 0, "chr1:100:-", "chrX:9:+", true),
            ("KMT2A--F", false, 6, 0, "chrX:9:+", "chrX:9:+", false),
            ("IGHV1--ABL1", false, 6, 0, "chr10:5:+", "chr2:7:+", false),
            ("CRLF2--IGHV1", true, 3, 0, "chrX:9:+", "chr1:100:-", null),
            ("IGHV1--H", true, 6, 7, "chrX:9:+", "chr10:5:+", null),
            ("ABL1--E", true, 2, 3, "chr10:5:+", "chr10:5:+", true),
            ("H--G", false, 1, 0, "chr1:100:-", "chr2:70:-", null),
            ("G--B", true, 1, 7, "chrX:9:+", "chr1:100:+", true),
            ("IGH--CRLF2X", false, 4, 1, "chr2:70:-", "chr2:7:+", false),
            ("C--BCR", false, 1, 3, "chrX:9:+", "chr2:70:-", null),
            ("KMT2A--E", false, 1, 0, "chr10:5:+", "chr1:100:-", false),
            ("P2RY8--A", false, 3, 0, "chrX:9:+", "chr2:7:+", null),
            ("G--ABL1", false, 0, 3, "chr2:7:+", "chr2:70:-", false),
            ("CRLF2--IGHV1", false, 1, 3, "chrX:9:+", "chr2:7:+", true),
            ("D--BCR", false, 0, 0, "chr2:70:-", "chr2:7:+", false),
            ("CRLF2--IGH", false, 0, 7, "chr1:100:-", "chr10:5:+", false),
            ("B--ABL1", true, 0, 0, "chr1:100:+", "chr1:100:-", null),
            ("CRLF2--IGH", false, 2, 0, "chr10:5:+", "chr10:5:+", null),
            ("IGH--G", false, 4, 7, "chrX:9:+", "chrX:9:+", null),
            ("F--C", false, 3, 2, "chr2:7:+", "chrX:9:+", null),
            ("H--A", true, 2, 0, "chrX:9:+", "chr2:7:+", null),
            ("IGH--KMT2A", false, 3, 0, "chr1:100:-", "chr10:5:+", null),
            ("B--F", true, 1, 3, "chr1:100:+", "chr2:70:-", null),
            ("A--IGHV1", false, 1, 0, "chrX:9:+", "chr10:5:+", false),
            ("IGH--CRLF2X", false, 2, 1, "chr2:70:-", "chr10:5:+", false),
        },
        new (string, bool, int, int, string, string, bool?)[]
        {
            ("E--KMT2A", false, 6, 7, "chrX:9:+", "chr10:5:+", true),
            ("IGHV1--A", false, 2, 1, "chr2:70:-", "chr2:7:+", true),
            ("CRLF2--P2RY8", false, 3, 0, "chr1:100:+", "chr10:5:+", true),
            ("ABL1--KMT2A", true, 6, 0, "chr1:100:+", "chr1:100:-", true),
            ("H--D", false, 3, 2, "chr10:5:+", "chrX:9:+", true),
            ("D--E", false, 2, 3, "chr2:70:-", "chr1:100:-", null),
            ("IGHV1--KMT2A", false, 6, 5, "chr1:100:-", "chr1:100:+", true),
            ("B--D", false, 6, 0, "chr2:7:+", "chr2:70:-", null),
            ("IGHV1--H", false, 3, 3, "chr1:100:-", "chr10:5:+", null),
            ("IGHV1--C", true, 6, 1, "chrX:9:+", "chr1:100:+", null),
            ("KMT2A--BCR", false, 3, 3, "chr2:7:+", "chr1:100:-", null),
            ("IGH--D", false, 1, 3, "chr10:5:+", "chr2:7:+", true),
            ("A--H", false, 0, 0, "chr10:5:+", "chr2:70:-", null),
            ("D--ABL1", false, 3, 7, "chr2:70:-", "chr2:7:+", false),
            ("KMT2A--D", false, 1, 0, "chr2:70:-", "chr2:7:+", true),
            ("D--IGHV1", false, 2, 1, "chr1:100:-", "chrX:9:+", null),
            ("C--BCR", true, 0, 5, "chrX:9:+", "chr1:100:+", null),
            ("KMT2A--F", false, 1, 3, "chr2:7:+", "chr10:5:+", true),
            ("IGHV1--G", false, 0, 1, "chr1:100:+", "chr10:5:+", null),
            ("F--A", false, 0, 7, "chr1:100:-", "chr1:100:+", null),
            ("CRLF2--B", false, 1, 0, "chr1:100:+", "chr2:7:+", null),
            ("A--IGHV1", false, 2, 5, "chr1:100:-", "chrX:9:+", true),
            ("C--H", false, 1, 3, "chr1:100:-", "chrX:9:+", true),
            ("E--C", true, 6, 5, "chr2:70:-", "chr1:100:-", null),
            ("IGH--CRLF2", false, 3, 0, "chrX:9:+", "chr1:100:+", null),
            ("IGH--CRLF2X", true, 1, 2, "chr2:7:+", "chr2:7:+", true),
            ("ABL1--IGHV1", true, 2, 1, "chr10:5:+", "chr10:5:+", false),
            ("H--F", false, 6, 0, "chr1:100:+", "chr1:100:+", false),
            ("F--P2RY8", true, 0, 7, "chr10:5:+", "chr1:100:+", null),
            ("E--P2RY8", false, 6, 0, "chr10:5:+", "chr2:7:+", null),
            ("F--D", false, 0, 0, "chr1:100:+", "chr1:100:+", false),
            ("E--B", true, 1, 0, "chr2:7:+", "chr2:7:+", null),
            ("ABL1--B", false, 6, 0, "chr1:100:+", "chr10:5:+", true),
            ("F--E", true, 3, 0, "chr10:5:+", "chr10:5:+", true),
            ("IGH--CRLF2X", false, 0, 1, "chr1:100:-", "chr1:100:+", true),
            ("IGHV1--KMT2A", false, 2, 7, "chr2:70:-", "chr2:70:-", null),
            ("C--P2RY8", false, 2, 0, "chrX:9:+", "chr1:100:+", true),
            ("C--P2RY8", true, 0, 0, "chr10:5:+", "chr1:100:-", true),
            ("C--F", false, 0, 7, "chr2:7:+", "chr1:100:+", null),
            ("H--BCR", false, 3, 3, "chr1:100:+", "chr10:5:+", true),
        },
    };

    private static readonly (int Set, int MinJ, int MinSum, int MinSpan, bool RequireLdas, bool Single, string Expected)[] PerlPipelineExpected =
    {
        (0, 1, 2, 5, true, true, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;E--KMT2A|chr2:70:-|chr1:100:+=9;P2RY8--C|chrX:9:+|chrX:9:+=8;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7;C--D|chr2:70:-|chr2:70:-=5;IGHV1--CRLF2|chr10:5:+|chr1:100:+=5"),
        (0, 0, 2, 5, true, true, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;E--KMT2A|chr2:70:-|chr1:100:+=9;P2RY8--C|chrX:9:+|chrX:9:+=8;CRLF2--E|chrX:9:+|chr1:100:+=7;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7;G--H|chr1:100:-|chr2:7:+=7;C--D|chr2:70:-|chr2:70:-=5;IGHV1--CRLF2|chr10:5:+|chr1:100:+=5"),
        (0, 0, 1, 1, false, false, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--F|chr1:100:-|chr10:5:+=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;G--CRLF2|chr10:5:+|chrX:9:+=16;CRLF2--G|chr2:7:+|chr1:100:-=12;IGH--CRLF2|chr1:100:-|chrX:9:+=12;BCR--F|chr10:5:+|chrX:9:+=12;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;E--KMT2A|chr2:70:-|chr1:100:+=9;P2RY8--C|chrX:9:+|chrX:9:+=8;D--C|chrX:9:+|chr1:100:+=8;A--F|chr2:70:-|chr1:100:+=8;CRLF2--E|chrX:9:+|chr1:100:+=7;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7;G--H|chr1:100:-|chr2:7:+=7;CRLF2--E|chr10:5:+|chr2:70:-=6;C--D|chr2:70:-|chr2:70:-=5;IGHV1--CRLF2|chr10:5:+|chr1:100:+=5;A--H|chrX:9:+|chr2:7:+=4;ABL1--C|chr2:70:-|chr2:70:-=4;F--P2RY8|chr2:70:-|chr1:100:-=4;IGHV1--ABL1|chr2:70:-|chr10:5:+=4;D--H|chr10:5:+|chr1:100:+=4;BCR--E|chrX:9:+|chr1:100:-=2"),
        (0, 1, 2, 5, false, true, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--F|chr1:100:-|chr10:5:+=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;IGH--CRLF2|chr1:100:-|chrX:9:+=12;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;E--KMT2A|chr2:70:-|chr1:100:+=9;P2RY8--C|chrX:9:+|chrX:9:+=8;D--C|chrX:9:+|chr1:100:+=8;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7;CRLF2--E|chr10:5:+|chr2:70:-=6;C--D|chr2:70:-|chr2:70:-=5;IGHV1--CRLF2|chr10:5:+|chr1:100:+=5"),
        (0, 0, 1, 1, true, false, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;CRLF2--G|chr2:7:+|chr1:100:-=12;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;E--KMT2A|chr2:70:-|chr1:100:+=9;P2RY8--C|chrX:9:+|chrX:9:+=8;CRLF2--E|chrX:9:+|chr1:100:+=7;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7;G--H|chr1:100:-|chr2:7:+=7;C--D|chr2:70:-|chr2:70:-=5;IGHV1--CRLF2|chr10:5:+|chr1:100:+=5;A--H|chrX:9:+|chr2:7:+=4;ABL1--C|chr2:70:-|chr2:70:-=4;IGHV1--ABL1|chr2:70:-|chr10:5:+=4;BCR--E|chrX:9:+|chr1:100:-=2"),
        (0, 2, 3, 2, true, true, "F--D|chr1:100:+|chrX:9:+=29;ABL1--A|chr2:7:+|chr1:100:+=24;P2RY8--A|chr1:100:-|chr2:70:-=24;IGH--CRLF2|chr2:7:+|chr1:100:-=21;CRLF2--P2RY8|chr2:7:+|chr2:70:-=17;CRLF2--IGHV1|chr10:5:+|chrX:9:+=16;P2RY8--IGH|chr2:70:-|chr1:100:-=10;B--E|chr2:70:-|chr2:7:+=9;CRLF2--IGHV1|chr2:70:-|chr10:5:+=7"),
        (1, 1, 2, 5, true, true, "IGH--G|chrX:9:+|chrX:9:+=23;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;G--KMT2A|chr1:100:-|chr2:70:-=11;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;A--D|chrX:9:+|chr2:7:+=8.5;C--BCR|chrX:9:+|chr2:70:-=7;CRLF2--IGH|chr1:100:-|chr10:5:+=7"),
        (1, 0, 2, 5, true, true, "IGH--G|chrX:9:+|chrX:9:+=23;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;G--KMT2A|chr1:100:-|chr2:70:-=11;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;A--D|chrX:9:+|chr2:7:+=8.5;C--BCR|chrX:9:+|chr2:70:-=7;CRLF2--IGH|chr1:100:-|chr10:5:+=7"),
        (1, 0, 1, 1, false, false, "KMT2A--F|chrX:9:+|chrX:9:+=24;KMT2A--E|chr1:100:-|chr1:100:+=24;IGHV1--ABL1|chr10:5:+|chr2:7:+=24;IGH--G|chrX:9:+|chrX:9:+=23;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;P2RY8--A|chrX:9:+|chr2:7:+=12;BCR--H|chr1:100:-|chr2:70:-=12;IGH--KMT2A|chr1:100:-|chr10:5:+=12;D--C|chr1:100:+|chr2:7:+=12;G--KMT2A|chr1:100:-|chr2:70:-=11;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;A--D|chrX:9:+|chr2:7:+=8.5;CRLF2--IGH|chr10:5:+|chr10:5:+=8;CRLF2--IGHV1|chrX:9:+|chr2:7:+=7;C--BCR|chrX:9:+|chr2:70:-=7;CRLF2--IGH|chr1:100:-|chr10:5:+=7;CRLF2--IGHV1|chrX:9:+|chr1:100:-=6;A--IGHV1|chrX:9:+|chr10:5:+=4;H--G|chr1:100:-|chr2:70:-=4;A--KMT2A|chr1:100:+|chr1:100:-=4;KMT2A--E|chr10:5:+|chr1:100:-=4;G--ABL1|chr2:7:+|chr2:70:-=3;IGHV1--B|chrX:9:+|chr2:7:+=1"),
        (1, 1, 2, 5, false, true, "KMT2A--F|chrX:9:+|chrX:9:+=24;KMT2A--E|chr1:100:-|chr1:100:+=24;IGHV1--ABL1|chr10:5:+|chr2:7:+=24;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;P2RY8--A|chrX:9:+|chr2:7:+=12;BCR--H|chr1:100:-|chr2:70:-=12;IGH--KMT2A|chr1:100:-|chr10:5:+=12;D--C|chr1:100:+|chr2:7:+=12;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;CRLF2--IGH|chr10:5:+|chr10:5:+=8;C--BCR|chrX:9:+|chr2:70:-=7;CRLF2--IGHV1|chrX:9:+|chr1:100:-=6"),
        (1, 0, 1, 1, true, false, "IGH--G|chrX:9:+|chrX:9:+=23;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;G--KMT2A|chr1:100:-|chr2:70:-=11;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;A--D|chrX:9:+|chr2:7:+=8.5;CRLF2--IGHV1|chrX:9:+|chr2:7:+=7;C--BCR|chrX:9:+|chr2:70:-=7;CRLF2--IGH|chr1:100:-|chr10:5:+=7;G--ABL1|chr2:7:+|chr2:70:-=3;IGHV1--B|chrX:9:+|chr2:7:+=1"),
        (1, 2, 3, 2, true, true, "IGH--G|chrX:9:+|chrX:9:+=23;CRLF2--IGH|chr2:70:-|chrX:9:+=18;IGH--CRLF2X|chr2:70:-|chr2:7:+=17;IGHV1--H|chrX:9:+|chr10:5:+=15.5;F--C|chr2:7:+|chrX:9:+=14;G--ABL1|chr1:100:-|chr1:100:-=13;IGH--CRLF2X|chr2:70:-|chr10:5:+=9;A--D|chrX:9:+|chr2:7:+=8.5;CRLF2--IGH|chr1:100:-|chr10:5:+=7"),
        (2, 1, 2, 5, true, true, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;ABL1--B|chr1:100:+|chr10:5:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;KMT2A--F|chr2:7:+|chr10:5:+=7;IGH--D|chr10:5:+|chr2:7:+=7;F--E|chr10:5:+|chr10:5:+=6"),
        (2, 0, 2, 5, true, true, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;ABL1--B|chr1:100:+|chr10:5:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;C--F|chr2:7:+|chr1:100:+=7;KMT2A--F|chr2:7:+|chr10:5:+=7;IGH--D|chr10:5:+|chr2:7:+=7;F--E|chr10:5:+|chr10:5:+=6"),
        (2, 0, 1, 1, false, false, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;B--D|chr2:7:+|chr2:70:-=24;H--F|chr1:100:+|chr1:100:+=24;ABL1--B|chr1:100:+|chr10:5:+=24;E--P2RY8|chr10:5:+|chr2:7:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;H--BCR|chr1:100:+|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;IGH--CRLF2|chrX:9:+|chr1:100:+=12;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;CRLF2--P2RY8|chr1:100:+|chr10:5:+=12;D--E|chr2:70:-|chr1:100:-=11;IGHV1--A|chr2:70:-|chr2:7:+=9;D--IGHV1|chr1:100:-|chrX:9:+=9;C--P2RY8|chrX:9:+|chr1:100:+=8;C--F|chr2:7:+|chr1:100:+=7;KMT2A--F|chr2:7:+|chr10:5:+=7;C--H|chr1:100:-|chrX:9:+=7;F--A|chr1:100:-|chr1:100:+=7;IGH--D|chr10:5:+|chr2:7:+=7;F--E|chr10:5:+|chr10:5:+=6;KMT2A--D|chr2:70:-|chr2:7:+=4;CRLF2--B|chr1:100:+|chr2:7:+=4;IGH--CRLF2X|chr1:100:-|chr1:100:+=1;IGHV1--G|chr1:100:+|chr10:5:+=1"),
        (2, 1, 2, 5, false, true, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;B--D|chr2:7:+|chr2:70:-=24;H--F|chr1:100:+|chr1:100:+=24;ABL1--B|chr1:100:+|chr10:5:+=24;E--P2RY8|chr10:5:+|chr2:7:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;KMT2A--F|chr2:7:+|chr10:5:+=7;F--E|chr10:5:+|chr10:5:+=6"),
        (2, 0, 1, 1, true, false, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;ABL1--B|chr1:100:+|chr10:5:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;H--BCR|chr1:100:+|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;CRLF2--P2RY8|chr1:100:+|chr10:5:+=12;D--E|chr2:70:-|chr1:100:-=11;IGHV1--A|chr2:70:-|chr2:7:+=9;D--IGHV1|chr1:100:-|chrX:9:+=9;C--P2RY8|chrX:9:+|chr1:100:+=8;C--F|chr2:7:+|chr1:100:+=7;KMT2A--F|chr2:7:+|chr10:5:+=7;C--H|chr1:100:-|chrX:9:+=7;F--A|chr1:100:-|chr1:100:+=7;IGH--D|chr10:5:+|chr2:7:+=7;F--E|chr10:5:+|chr10:5:+=6;KMT2A--D|chr2:70:-|chr2:7:+=4;IGH--CRLF2X|chr1:100:-|chr1:100:+=1;IGHV1--G|chr1:100:+|chr10:5:+=1"),
        (2, 2, 3, 2, true, true, "E--KMT2A|chrX:9:+|chr10:5:+=31;IGHV1--KMT2A|chr1:100:-|chr1:100:+=29;ABL1--B|chr1:100:+|chr10:5:+=24;D--ABL1|chr2:70:-|chr2:7:+=19;KMT2A--BCR|chr2:7:+|chr1:100:-=15;IGHV1--KMT2A|chr2:70:-|chr2:70:-=15;IGHV1--H|chr1:100:-|chr10:5:+=15;E--C|chr2:70:-|chr1:100:-=14.5;H--D|chr10:5:+|chrX:9:+=14;A--IGHV1|chr1:100:-|chrX:9:+=13;IGHV1--C|chrX:9:+|chr1:100:+=12.5;ABL1--KMT2A|chr1:100:+|chr1:100:-=12;F--E|chr10:5:+|chr10:5:+=6"),
    };

    [Test]
    public void DetectFusions_MatchesStarFusionPerlPipeline_LdasBreakpointSelectionAndOrder()
    {
        Assert.Multiple(() =>
        {
            foreach (var e in PerlPipelineExpected)
            {
                var candidates = PerlPipelineRows[e.Set].Select(r =>
                {
                    string[] genes = r.Name.Split("--");
                    return new Candidate(genes[0], genes[1], r.J, 0, r.S, NonReferenceSplice: r.NonRef,
                        LargeAnchorSupport: r.Ldas, LeftBreakpoint: r.Left, RightBreakpoint: r.Right);
                }).ToArray();
                var options = new OncologyAnalyzer.FusionFilterOptions(
                    MaxPromiscuity: int.MaxValue, RequireLdas: e.RequireLdas, SingleFusionPerBreakpoint: e.Single);
                var calls = OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds(e.MinJ, e.MinSum, e.MinSpan), options);
                string actual = string.Join(";", calls.Select(c =>
                    $"{c.Gene5Prime}--{c.Gene3Prime}|{c.LeftBreakpoint}|{c.RightBreakpoint}=" + c.Score.ToString(CultureInfo.InvariantCulture)));
                // The oracle lists the sort_fusions order, i.e. the order of the STAR-Fusion.filter stage. The final output order is that of
                // promiscuity_filter.pl (score 4J+S without the non-reference penalty, then name; A1-8), which is locked by
                // DetectFusions_MatchesStarFusionPerlPipelineOrder_*; here the surviving set and the scores are compared.
                Assert.That(actual.Split(';').OrderBy(x => x, StringComparer.Ordinal),
                    Is.EqualTo(e.Expected.Split(';').OrderBy(x => x, StringComparer.Ordinal)),
                    $"set={e.Set} min_J={e.MinJ} min_sum={e.MinSum} min_span={e.MinSpan} LDAS={e.RequireLdas} single={e.Single}");
            }
        });
    }

    [TestCase("IGH--CRLF2", true)]
    [TestCase("IGHV1--CRLF2", true)]
    [TestCase("CRLF2--IGH", true)]
    [TestCase("CRLF2--IGHV1", true)]
    [TestCase("XIGH--CRLF2", false)]
    [TestCase("IGH--CRLF2X", false)]
    [TestCase("P2RY8--CRLF2", false)]
    [TestCase("ABL1--CRLF2", false)]
    public void HasJunctionReadsException_MatchesCtatAnnotFilterRule(string name, bool expected)
    {
        // perl: AnnotFilterRule::fusion_has_junction_reads_exception($name) on the live unversioned AnnotFilterRule.pm.
        Assert.That(OncologyAnalyzer.HasJunctionReadsException(name), Is.EqualTo(expected));
    }

    [Test]
    public void DetectFusions_BuiltInJunctionReadsException_ExemptsIghCrlf2_AndCallerPredicateOverrides()
    {
        // J = 0, S = 6 >= min_spanning_frags_only (5): dropped by min_junction_reads = 1 unless exempt.
        var igh = new Candidate("IGH", "CRLF2", 0, 0, 6);
        var other = new Candidate("ABL1", "BCR", 0, 0, 6);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { igh, other }).Select(c => c.Gene5Prime), Is.EqualTo(new[] { "IGH" }));
        var off = new OncologyAnalyzer.FusionFilterOptions(JunctionReadsException: _ => false);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { igh, other }, null, off), Is.Empty, "override disables the built-in rule");
        var custom = new OncologyAnalyzer.FusionFilterOptions(JunctionReadsException: n => n == "ABL1--BCR");
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { igh, other }, null, custom).Select(c => c.Gene5Prime), Is.EqualTo(new[] { "ABL1" }));
    }

    [Test]
    public void DetectFusions_RequireLdas_DropsSplitOnlyWithoutLargeAnchorSupport()
    {
        // Perl: `$S < 0.5 && $REQUIRE_LDAS && $ldas !~ /YES/i` — an undefined ldas does not match, so it is dropped.
        var noInfo = new Candidate("A", "B", 3, 0, 0);
        var no = new Candidate("C", "D", 3, 0, 0, LargeAnchorSupport: false);
        var yes = new Candidate("E", "F", 3, 0, 0, LargeAnchorSupport: true);
        var spanning = new Candidate("G", "H", 3, 0, 1);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { noInfo, no, yes, spanning }).Select(c => c.Gene5Prime).OrderBy(x => x),
            Is.EqualTo(new[] { "E", "G" }));
        var off = new OncologyAnalyzer.FusionFilterOptions(RequireLdas: false);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { noInfo, no, yes, spanning }, null, off), Has.Count.EqualTo(4));
    }

    [Test]
    public void DetectFusions_SingleFusionPerBreakpoint_KeepsBestScore_AndTieBreaksByBreakpointDescending()
    {
        var best = new Candidate("A", "B", 5, 0, 2, LeftBreakpoint: "chr1:1:+", RightBreakpoint: "chr2:2:+");
        var worse = new Candidate("C", "D", 3, 0, 2, LeftBreakpoint: "chr1:1:+", RightBreakpoint: "chr2:2:+");
        var noKey = new Candidate("E", "F", 1, 0, 2);
        var calls = OncologyAnalyzer.DetectFusions(new[] { worse, best, noKey });
        Assert.That(calls.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "A", "E" }));
        var keep = new OncologyAnalyzer.FusionFilterOptions(SingleFusionPerBreakpoint: false);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { worse, best, noKey }, null, keep), Has.Count.EqualTo(3));
    }

    #endregion
    #region AnnotFilterRule / RT-artifact filter / pipeline order (Perl originals, A1-3/A1-4/A1-8)

    // Produced by executing the ORIGINAL Perl: AnnotFilterRule::examine_fusion_prediction (CTAT AnnotFilterRule.Dec152026.pm),
    // the main loop of STAR-Fusion util/filter_likely_RT_artifacts.pl, the sort statements of FusionFilter util/blast_filter.pl and
    // util/promiscuity_filter.pl, remove_promiscuous_fusions, and the STAR-Fusion.filter subs (perl 5.38.2); inputs are random.
    // "UNDEF" = Perl undef.

    private static readonly (string Name, string Annots, string Left, string Right, string Expected)[] PerlAnnotCases =
    {
        ("HLA-A--B", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "UNDEF", "chr1:1:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves HLA gene"),
        ("A--B", "[\"INTRACHROMOSOMAL\"]", "CHRM:5:-", "CHRM:5:-", "involves a mitochondrial gene"),
        ("X", "[\"BodyMap\",\"ConjoinG\"]", "chrMx:5", "chrMx:5", "possible red herring as found in: BodyMap,ConjoinG"),
        ("A--IGLL5", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "CHRM:5:-", "chr1:1:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves a mitochondrial gene"),
        ("HLA-A--B", "[\"ChimerPub\",\"BodyMap\"]", "UNDEF", "CHRM:5:-", "PASS"),
        ("IGH-- ", "[\"INTRACHROMOSOMAL\"]", "chrMx:5", "CHRM:5:-", "involves a mitochondrial gene"),
        ("HLA-A--B", "[\"INTRACHROMOSOMAL\"]", "chr2:9:+", "chr1:1:+", "involves HLA gene"),
        ("B--HLA-C", "0", "chrMx:5", "chr2:9:+", "involves HLA gene"),
        ("IGL--IGK", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chr2:9:+", "chrMx:5", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; immunoglobulin gene rearrangement"),
        ("X", "[\"xMitelmanx\"]", "chrMx:5", "chrMx:5", "PASS"),
        ("IGH-- ", "[\"INTRACHROMOSOMAL\"]", "chrMx:5", "chr1:1:+", "PASS"),
        ("IGHV1--IGKC", "[\"INTRACHROMOSOMAL\"]", "UNDEF", "UNDEF", "immunoglobulin gene rearrangement"),
        ("B--HLA-C", "[\"xMitelmanx\"]", "chrM:5:-", "chr1:1:+", "PASS"),
        ("IGL--IGK", "UNDEF", "CHRM:5:-", "chrMx:5", "involves a mitochondrial gene; immunoglobulin gene rearrangement"),
        ("A--IGLL5", "[\"ChimerPub\",\"BodyMap\"]", "CHRM:5:-", "chrM:5:-", "PASS"),
        ("IG--IGH", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "CHRM:5:-", "chr2:9:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves a mitochondrial gene"),
        ("IG--IGH", "[\"BodyMap\",\"ConjoinG\"]", "chr1:1:+", "chrMx:5", "possible red herring as found in: BodyMap,ConjoinG"),
        ("IGH--CRLF2", "[\"Mitelman\"]", "chr1:1:+", "CHRM:5:-", "PASS"),
        ("A--IGLL5", "[\"xMitelmanx\"]", "UNDEF", "chr2:9:+", "PASS"),
        ("X", "0", "CHRM:5:-", "chrMx:5", "involves a mitochondrial gene"),
        ("HLA-A--B", "UNDEF", "chr2:9:+", "chrMx:5", "involves HLA gene"),
        ("X", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chr2:9:+", "UNDEF", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal"),
        ("IGH--CRLF2", "0", "chr1:1:+", "CHRM:5:-", "involves a mitochondrial gene"),
        ("X", "0", "chrM:5:-", "chr1:1:+", "involves a mitochondrial gene"),
        ("HLA-A--B", "[\"BodyMap\"]", "UNDEF", "chr2:9:+", "possible red herring as found in: BodyMap; involves HLA gene"),
        ("X", "[\"INTRACHROMOSOMAL\"]", "CHRM:5:-", "UNDEF", "involves a mitochondrial gene"),
        ("IGHV1--IGKC", "[\"Mitelman\"]", "chrMx:5", "chr1:1:+", "PASS"),
        ("IGH--CRLF2", "0", "chrM:5:-", "UNDEF", "involves a mitochondrial gene"),
        ("B--HLA-C", "[\"INTRACHROMOSOMAL\"]", "chr2:9:+", "chr2:9:+", "involves HLA gene"),
        ("X", "UNDEF", "UNDEF", "UNDEF", "PASS"),
        ("IGH-- ", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "CHRM:5:-", "UNDEF", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves a mitochondrial gene"),
        ("HLA-A--B", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chrM:5:-", "UNDEF", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves a mitochondrial gene; involves HLA gene"),
        ("IG--IGH", "[\"ChimerPub\",\"BodyMap\"]", "UNDEF", "chrMx:5", "PASS"),
        ("A--IGLL5", "0", "CHRM:5:-", "chr2:9:+", "involves a mitochondrial gene"),
        ("IGL--IGK", "[\"xMitelmanx\"]", "CHRM:5:-", "UNDEF", "PASS"),
        ("IGL--IGK", "", "chrM:5:-", "UNDEF", "involves a mitochondrial gene; immunoglobulin gene rearrangement"),
        ("A--IGLL5", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chrM:5:-", "chr1:1:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves a mitochondrial gene"),
        ("A--B", "", "chrMx:5", "chrMx:5", "PASS"),
        ("IGH-- ", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chr2:9:+", "chr2:9:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal"),
        ("IG--IGH", "[\"Mitelman\"]", "chr2:9:+", "UNDEF", "PASS"),
        ("X", "[\"ChimerPub\",\"BodyMap\"]", "UNDEF", "CHRM:5:-", "PASS"),
        ("HLA-A--B", "[\"INTRACHROMOSOMAL\"]", "CHRM:5:-", "chr1:1:+", "involves a mitochondrial gene; involves HLA gene"),
        ("IGL--IGK", "[\"BodyMap\",\"ConjoinG\"]", "CHRM:5:-", "UNDEF", "possible red herring as found in: BodyMap,ConjoinG; involves a mitochondrial gene; immunoglobulin gene rearrangement"),
        ("IGH-- ", "[\"BodyMap\",\"ConjoinG\"]", "chr2:9:+", "chr1:1:+", "possible red herring as found in: BodyMap,ConjoinG"),
        ("A--B", "[\"Mitelman\"]", "CHRM:5:-", "UNDEF", "PASS"),
        ("A--IGLL5", "[\"ChimerPub\",\"BodyMap\"]", "chr1:1:+", "chr2:9:+", "PASS"),
        ("IG--IGH", "[\"ChimerPub\",\"BodyMap\"]", "chrM:5:-", "chrMx:5", "PASS"),
        ("B--HLA-C", "[\"xMitelmanx\"]", "UNDEF", "UNDEF", "PASS"),
        ("IGKC--A", "[\"BodyMap\"]", "chr2:9:+", "chr2:9:+", "possible red herring as found in: BodyMap"),
        ("HLA-A--B", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chr2:9:+", "chr1:1:+", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal; involves HLA gene"),
        ("IGH-- ", "[\"HGNC_GENEFAM\",\"DGD_PARALOGS\",\"Greger_Normal\",\"Babiceanu_Normal\",\"GTEx_recurrent_StarF2019\"]", "chrMx:5", "chrMx:5", "possible red herring as found in: GTEx_recurrent_StarF2019,DGD_PARALOGS,HGNC_GENEFAM,Greger_Normal,Babiceanu_Normal"),
        ("X", "[\"xMitelmanx\"]", "CHRM:5:-", "CHRM:5:-", "PASS"),
        ("A--B", "UNDEF", "CHRM:5:-", "CHRM:5:-", "involves a mitochondrial gene"),
        ("A--B", "UNDEF", "chr1:1:+", "UNDEF", "PASS"),
        ("IGH-- ", "[\"BodyMap\",\"ConjoinG\"]", "CHRM:5:-", "chrMx:5", "possible red herring as found in: BodyMap,ConjoinG; involves a mitochondrial gene"),
        ("IGH-- ", "[\"BodyMap\"]", "chrM:5:-", "chrMx:5", "possible red herring as found in: BodyMap; involves a mitochondrial gene"),
        ("IGH--CRLF2", "[\"Mitelman\"]", "chr2:9:+", "chrMx:5", "PASS"),
        ("IGH-- ", "UNDEF", "UNDEF", "chr2:9:+", "PASS"),
        ("HLA-A--B", "", "chrMx:5", "chrMx:5", "involves HLA gene"),
        ("IGH-- ", "[\"Mitelman\"]", "CHRM:5:-", "chr2:9:+", "PASS"),
    };

    // (id, name, J, annots, left dinuc, right dinuc); expected = comma-separated ids of the rows kept, in output order.
    private static readonly ((int Id, string Name, int J, string Annots, string L, string R)[] Rows, string Expected)[] PerlRtGroups =
    {
        (new (int, string, int, string, string, string)[]
        {
            (0, "G--H", 3, "", "gt", "ag"),
            (1, "CRLF2--IGHV2", 1, "[\"pre_ChimerPub\"]", "GT", "TT"),
            (2, "E--F", 1, "[\"pre_ChimerPub\"]", "GT", "AG"),
            (3, "C--D", 1, "[\"pre_ChimerPub\"]", "AA", "TT"),
            (4, "CRLF2--IGHV2", 8, "", "GT", "TT"),
            (5, "G--H", 3, "[\"HaasMedCancer\"]", "GC", "AG"),
            (6, "A--B", 2, "", "AA", "TT"),
            (7, "G--H", 3, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            (8, "E--F", 1, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            (9, "CRLF2--IGHV2", 5, "[\"Mitelmanx\"]", "AT", "AC"),
            (10, "CRLF2--IGHV2", 3, "[\"HaasMedCancer\"]", "GC", "AG"),
            (11, "E--F", 5, "", "gt", "ag"),
            (12, "IGH--X", 2, "[\"pre_ChimerPub\"]", "CT", "AC"),
            (13, "E--F", 2, "[\"Mitelmanx\"]", "GC", "AG"),
        }, "4,11,9,10,7,5,0,13,12,8,2,1"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "IGH--X", 2, "[\"HaasMedCancer\"]", "GT", "TT"),
            (1, "IGH--X", 2, "", "GT", "TT"),
            (2, "A--B", 2, "[\"Mitelmanx\"]", "gt", "ag"),
            (3, "E--F", 8, "[\"Mitelmanx\"]", "AA", "TT"),
            (4, "E--F", 2, "[\"HaasMedCancer\"]", "GT", "TT"),
            (5, "K@--Z", 1, "[\"Mitelmanx\"]", "AA", "TT"),
            (6, "K@--Z", 2, "[\"pre_ChimerPub\"]", "GC", "AG"),
            (7, "IGH--X", 3, "[\"pre_ChimerPub\"]", "GC", "AG"),
            (8, "A--B", 8, "[\"ChimerKB\",\"BodyMap\"]", "GT", "AG"),
            (9, "A--B", 3, "[\"Mitelmanx\"]", "gt", "ag"),
            (10, "CRLF2--IGHV2", 2, "[\"Mitelmanx\"]", "GT", "AG"),
            (11, "G--H", 8, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (12, "A--B", 3, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (13, "A--B", 3, "[\"Mitelman\"]", "GC", "AG"),
        }, "11,8,13,12,9,7,10,6,2,1,0,5"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "E--F", 8, "[\"Mitelman\"]", "GT", "TT"),
            (1, "CRLF2--IGHV2", 1, "[\"Mitelmanx\"]", "GC", "AG"),
            (2, "CRLF2--IGHV2", 1, "[\"pre_ChimerPub\"]", "GT", "TT"),
            (3, "G--H", 3, "[\"Mitelman\"]", "GT", "TT"),
            (4, "C--D", 2, "", "?", "?"),
            (5, "C--D", 2, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (6, "G--H", 3, "[\"HaasMedCancer\"]", "GT", "TT"),
            (7, "A--B", 3, "", "CT", "AC"),
            (8, "E--F", 3, "[\"HaasMedCancer\"]", "GT", "AG"),
            (9, "C--D", 2, "[\"Mitelman\"]", "gt", "ag"),
            (10, "K@--Z", 1, "[\"Mitelman\"]", "CT", "AC"),
            (11, "E--F", 3, "[\"HaasMedCancer\"]", "AT", "AC"),
            (12, "K@--Z", 8, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (13, "IGH--X", 3, "[\"Mitelmanx\"]", "GT", "AG"),
        }, "12,0,13,11,8,6,3,9,5,10,2,1"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "IGH--X", 5, "", "GC", "AG"),
            (1, "A--B", 8, "", "GT", "TT"),
            (2, "A--B", 5, "[\"ChimerKB\",\"BodyMap\"]", "GT", "TT"),
            (3, "K@--Z", 2, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (4, "IGH--X", 8, "", "CT", "AC"),
            (5, "K@--Z", 3, "[\"Mitelmanx\"]", "AT", "AC"),
            (6, "K@--Z", 3, "[\"HaasMedCancer\"]", "GT", "TT"),
            (7, "E--F", 5, "[\"Mitelman\"]", "GT", "TT"),
            (8, "C--D", 3, "", "GC", "AG"),
            (9, "CRLF2--IGHV2", 1, "[\"ChimerKB\",\"BodyMap\"]", "GT", "TT"),
            (10, "IGH--X", 3, "[\"pre_ChimerPub\"]", "CT", "AC"),
            (11, "K@--Z", 3, "[\"ChimerKB\",\"BodyMap\"]", "GC", "AG"),
            (12, "E--F", 3, "[\"HaasMedCancer\"]", "GC", "AG"),
            (13, "K@--Z", 2, "[\"Mitelmanx\"]", "GT", "TT"),
        }, "4,7,0,12,11,10,8,6,5,13,3,9"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "C--D", 3, "[\"Mitelmanx\"]", "GT", "AG"),
            (1, "A--B", 3, "[\"pre_ChimerPub\"]", "?", "?"),
            (2, "E--F", 2, "[\"ChimerKB\",\"BodyMap\"]", "GC", "AG"),
            (3, "CRLF2--IGHV2", 1, "[\"ChimerKB\",\"BodyMap\"]", "GT", "AG"),
            (4, "IGH--X", 3, "", "AT", "AC"),
            (5, "K@--Z", 3, "[\"pre_ChimerPub\"]", "AA", "TT"),
            (6, "CRLF2--IGHV2", 8, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            (7, "DUX4--Y", 3, "[\"HaasMedCancer\"]", "GT", "AG"),
            (8, "G--H", 8, "[\"Mitelmanx\"]", "GC", "AG"),
            (9, "CRLF2--IGHV2", 8, "[\"Mitelman\"]", "gt", "ag"),
            (10, "G--H", 2, "[\"Mitelmanx\"]", "GC", "AG"),
            (11, "C--D", 5, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (12, "K@--Z", 2, "[\"HaasMedCancer\"]", "CT", "AC"),
            (13, "E--F", 1, "[\"Mitelman\"]", "?", "?"),
        }, "9,8,6,11,7,5,4,0,12,10,2,13,3"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "K@--Z", 1, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            (1, "K@--Z", 1, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (2, "C--D", 2, "[\"Mitelmanx\"]", "GT", "AG"),
            (3, "A--B", 5, "", "gt", "ag"),
            (4, "DUX4--Y", 3, "[\"Mitelman\"]", "AA", "TT"),
            (5, "G--H", 5, "[\"Mitelman\"]", "GC", "AG"),
            (6, "G--H", 8, "[\"pre_ChimerPub\"]", "GC", "AG"),
            (7, "A--B", 5, "", "GT", "AG"),
            (8, "G--H", 2, "", "?", "?"),
            (9, "C--D", 5, "[\"HaasMedCancer\"]", "CT", "AC"),
            (10, "E--F", 2, "", "AA", "TT"),
            (11, "A--B", 2, "[\"pre_ChimerPub\"]", "AA", "TT"),
            (12, "E--F", 5, "", "?", "?"),
            (13, "K@--Z", 3, "[\"Mitelmanx\"]", "AA", "TT"),
        }, "6,9,7,5,3,13,4,2,1,0"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "G--H", 3, "[\"HaasMedCancer\"]", "CT", "AC"),
            (1, "C--D", 2, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (2, "DUX4--Y", 8, "[\"Mitelman\"]", "AA", "TT"),
            (3, "G--H", 2, "[\"Mitelman\"]", "GT", "AG"),
            (4, "IGH--X", 2, "[\"pre_ChimerPub\"]", "GC", "AG"),
            (5, "A--B", 5, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            (6, "K@--Z", 3, "[\"Mitelmanx\"]", "CT", "AC"),
            (7, "K@--Z", 1, "[\"Mitelmanx\"]", "?", "?"),
            (8, "DUX4--Y", 2, "[\"ChimerKB\",\"BodyMap\"]", "GT", "AG"),
            (9, "C--D", 3, "[\"HaasMedCancer\"]", "GT", "AG"),
            (10, "C--D", 3, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (11, "CRLF2--IGHV2", 2, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (12, "DUX4--Y", 3, "[\"pre_ChimerPub\"]", "AA", "TT"),
            (13, "A--B", 5, "[\"Mitelmanx\"]", "AA", "TT"),
        }, "2,12,10,9,6,0,11,8,4,3,1,7"),
        (new (int, string, int, string, string, string)[]
        {
            (0, "IGH--X", 1, "[\"Mitelmanx\"]", "AA", "TT"),
            (1, "C--D", 5, "[\"Mitelmanx\"]", "GT", "AG"),
            (2, "A--B", 2, "[\"pre_ChimerPub\"]", "GT", "TT"),
            (3, "E--F", 5, "", "AA", "TT"),
            (4, "CRLF2--IGHV2", 2, "[\"pre_ChimerPub\"]", "GC", "AG"),
            (5, "DUX4--Y", 1, "[\"Mitelmanx\"]", "AT", "AC"),
            (6, "CRLF2--IGHV2", 8, "", "GT", "AG"),
            (7, "C--D", 3, "[\"Mitelmanx\"]", "AA", "TT"),
            (8, "G--H", 8, "[\"Mitelmanx\"]", "AT", "AC"),
            (9, "E--F", 5, "[\"Mitelmanx\"]", "GC", "AG"),
            (10, "G--H", 3, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (11, "K@--Z", 3, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            (12, "CRLF2--IGHV2", 2, "[\"Mitelman\"]", "GC", "AG"),
            (13, "A--B", 1, "[\"HaasMedCancer\"]", "CT", "AC"),
        }, "8,6,9,1,11,10,12,4,5,0"),
    };

    private static readonly (string Name, bool NonRef, int J, int S, string Left, string Right, bool Ldas, string Annots, string L, string R)[][] PerlOrderRows =
    {
        new (string, bool, int, int, string, string, bool, string, string, string)[]
        {
            ("D--CRLF2", false, 9, 5, "chrX:9:+", "chr10:5:+", true, "", "GT", "AG"),
            ("BCR--A", false, 2, 2, "chr2:7:+", "chr10:5:+", false, "[\"DGD_PARALOGS\"]", "gt", "ag"),
            ("IGKC--E", false, 9, 5, "chr10:5:+", "chrX:9:+", false, "[\"HaasMedCancer\"]", "GT", "AG"),
            ("B--H", true, 3, 3, "chr1:100:-", "chr2:7:+", true, "", "gt", "ag"),
            ("DUX4--B", false, 6, 7, "chrm:60:-", "chrM:50:+", false, "0", "GT", "TT"),
            ("C--F", false, 6, 7, "chrX:9:+", "chr10:5:+", true, "", "?", "?"),
            ("DUX4--ABL1", false, 6, 3, "chr2:70:-", "chr2:70:-", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "GT", "TT"),
            ("IGHV1--IGKC", true, 1, 7, "chr2:7:+", "chr2:7:+", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GT", "TT"),
            ("TP53--DUX4", false, 6, 0, "chrm:60:-", "chr2:70:-", true, "", "GC", "AG"),
            ("CRLF2--E", false, 6, 2, "chr2:70:-", "chrM:50:+", false, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            ("KMT2A--CRLF2", true, 6, 2, "chrm:60:-", "chrm:60:-", true, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            ("CRLF2--IGHV1", true, 4, 0, "chr10:5:+", "chr2:7:+", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "GT", "TT"),
            ("IGHV1--DUX4", false, 6, 0, "chr10:5:+", "chrM:50:+", true, "[\"NotMitelmanX\"]", "?", "?"),
            ("IGLL5--C", false, 2, 0, "chr1:100:+", "chr1:100:-", true, "[\"ChimerKB\",\"BodyMap\"]", "AA", "TT"),
            ("G--TP53", false, 3, 2, "chr2:7:+", "chrX:9:+", true, "", "AA", "TT"),
            ("CRLF2--IGH", true, 6, 3, "chrX:9:+", "chr10:5:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "AT", "AC"),
            ("F--IGLL5", true, 2, 5, "chr1:100:-", "chr1:100:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "?", "?"),
            ("IGH--E", false, 3, 7, "chrM:50:+", "chrX:9:+", false, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            ("D--IGLL5", true, 2, 7, "chr1:100:-", "chr1:100:-", true, "", "GT", "AG"),
            ("BCR--MT-ND1", true, 3, 0, "chr2:70:-", "chr2:70:-", true, "", "gt", "ag"),
            ("TP53--MT-ND1", false, 1, 7, "chr2:70:-", "chrm:60:-", false, "", "GT", "TT"),
            ("ABL1--C", false, 1, 5, "chr1:100:+", "chr2:70:-", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "gt", "ag"),
            ("IGKC--IGLL5", true, 1, 0, "chr10:5:+", "chrM:50:+", true, "", "GT", "TT"),
            ("DUX4--G", false, 0, 3, "chrX:9:+", "chrM:50:+", true, "[\"NotMitelmanX\"]", "?", "?"),
            ("F--E", true, 0, 7, "chr10:5:+", "chr10:5:+", true, "", "AA", "TT"),
            ("IGKC--IGLL5", true, 0, 0, "chrm:60:-", "chr1:100:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "AA", "TT"),
            ("D--A", true, 0, 2, "chrM:50:+", "chr2:7:+", true, "[\"Mitelman\"]", "?", "?"),
            ("TP53--F", false, 1, 3, "chr2:7:+", "chrX:9:+", false, "[\"NotMitelmanX\"]", "CT", "AC"),
            ("H--G", false, 2, 7, "chrX:9:+", "chrm:60:-", true, "0", "GC", "AG"),
            ("IGKC--BCR", true, 6, 5, "chr2:70:-", "chr2:7:+", true, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("DUX4--B", false, 9, 2, "chrM:50:+", "chrM:50:+", true, "", "AT", "AC"),
            ("KMT2A--IGLL5", false, 2, 5, "chr1:100:-", "chr1:100:-", false, "", "CT", "AC"),
            ("A--MT-ND1", true, 2, 0, "chr1:100:+", "chr1:100:-", true, "0", "AT", "AC"),
            ("H--C", true, 2, 7, "chr1:100:-", "chr1:100:-", false, "", "GT", "TT"),
            ("D--TP53", true, 3, 5, "chr1:100:+", "chr10:5:+", false, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "?", "?"),
            ("IGH--CRLF2", true, 3, 1, "chr1:100:+", "chrM:50:+", true, "", "AA", "TT"),
            ("IGKC--IGLL5", false, 6, 5, "chr2:7:+", "chr1:100:+", true, "", "AA", "TT"),
            ("BCR--KMT2A", true, 3, 2, "chrM:50:+", "chrM:50:+", true, "[\"Mitelman\"]", "gt", "ag"),
            ("E--F", false, 1, 2, "chrm:60:-", "chrM:50:+", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "AA", "TT"),
            ("B--TP53", false, 1, 2, "chr1:100:+", "chr2:7:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "AA", "TT"),
            ("D--IGKC", false, 3, 7, "chr10:5:+", "chrM:50:+", true, "0", "AA", "TT"),
            ("ABL1--IGH", true, 4, 2, "chrM:50:+", "chr1:100:-", true, "0", "GT", "TT"),
            ("C--H", false, 4, 3, "chr10:5:+", "chr2:70:-", false, "0", "?", "?"),
            ("F--G", false, 2, 2, "chrM:50:+", "chrm:60:-", true, "", "GT", "TT"),
            ("TP53--DUX4", false, 3, 3, "chrm:60:-", "chrM:50:+", false, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
        },
        new (string, bool, int, int, string, string, bool, string, string, string)[]
        {
            ("BCR--TP53", false, 0, 7, "chr1:100:+", "chr10:5:+", true, "[\"DGD_PARALOGS\"]", "GT", "TT"),
            ("TP53--DUX4", false, 6, 2, "chrm:60:-", "chrX:9:+", false, "[\"Mitelman\"]", "gt", "ag"),
            ("IGH--CRLF2", true, 6, 5, "chr1:100:+", "chrM:50:+", true, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            ("HLA-A--IGKC", true, 9, 0, "chr2:70:-", "chrX:9:+", true, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("A--B", false, 0, 5, "chr1:100:+", "chr2:7:+", false, "", "AT", "AC"),
            ("A--D", false, 2, 2, "chr1:100:-", "chr2:70:-", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GC", "AG"),
            ("IGHV1--IGKC", false, 6, 7, "chr10:5:+", "chrM:50:+", false, "0", "GT", "AG"),
            ("IGH--A", false, 2, 1, "chr1:100:+", "chr2:70:-", true, "[\"HaasMedCancer\"]", "GT", "TT"),
            ("D--F", false, 1, 5, "chrX:9:+", "chr1:100:-", false, "[\"DGD_PARALOGS\"]", "CT", "AC"),
            ("TP53--IGH", true, 6, 7, "chr1:100:-", "chrX:9:+", false, "", "GC", "AG"),
            ("E--B", true, 0, 5, "chr2:70:-", "chr2:7:+", true, "[\"NotMitelmanX\"]", "AA", "TT"),
            ("IGHV1--BCR", false, 1, 3, "chr1:100:+", "chrm:60:-", true, "0", "gt", "ag"),
            ("TP53--D", false, 1, 0, "chrM:50:+", "chr10:5:+", false, "", "GC", "AG"),
            ("DUX4--C", false, 0, 2, "chrM:50:+", "chr10:5:+", true, "", "AA", "TT"),
            ("CRLF2--IGHV1", false, 4, 2, "chrM:50:+", "chrM:50:+", true, "0", "AA", "TT"),
            ("BCR--H", false, 0, 5, "chr10:5:+", "chr1:100:+", true, "[\"DGD_PARALOGS\"]", "AT", "AC"),
            ("CRLF2--IGHV1", true, 1, 5, "chr1:100:+", "chr10:5:+", true, "[\"DGD_PARALOGS\"]", "AT", "AC"),
            ("IGH--F", true, 2, 5, "chr1:100:+", "chr1:100:+", true, "0", "GT", "AG"),
            ("MT-ND1--ABL1", false, 9, 2, "chr2:7:+", "chr1:100:-", true, "0", "GC", "AG"),
            ("D--E", false, 9, 0, "chrX:9:+", "chrm:60:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "gt", "ag"),
            ("B--ABL1", false, 1, 3, "chrm:60:-", "chr1:100:-", true, "[\"Mitelman\"]", "GT", "AG"),
            ("TP53--DUX4", true, 1, 2, "chrm:60:-", "chr1:100:-", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "?", "?"),
            ("CRLF2--IGHV1", false, 6, 1, "chrX:9:+", "chr1:100:+", true, "[\"Mitelman\"]", "AT", "AC"),
            ("TP53--IGH", false, 9, 0, "chr2:70:-", "chrX:9:+", true, "0", "GT", "TT"),
            ("TP53--DUX4", true, 6, 3, "chr2:7:+", "chrm:60:-", true, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            ("CRLF2--A", false, 9, 2, "chrX:9:+", "chrM:50:+", true, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("TP53--G", true, 2, 1, "chrM:50:+", "chr1:100:-", false, "[\"Mitelman\"]", "AT", "AC"),
            ("IGH--CRLF2", false, 2, 0, "chr1:100:-", "chr10:5:+", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GT", "TT"),
            ("DUX4--IGH", false, 0, 0, "chr1:100:+", "chr2:7:+", true, "", "AA", "TT"),
            ("CRLF2--H", false, 1, 7, "chr1:100:+", "chr10:5:+", true, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            ("IGKC--A", true, 9, 5, "chr2:7:+", "chrm:60:-", true, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("BCR--DUX4", false, 0, 5, "chr1:100:+", "chrm:60:-", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "GT", "AG"),
            ("A--D", false, 4, 1, "chrM:50:+", "chrm:60:-", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "?", "?"),
            ("TP53--DUX4", false, 6, 7, "chr2:70:-", "chr1:100:-", true, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            ("A--CRLF2", false, 6, 2, "chrM:50:+", "chrm:60:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "gt", "ag"),
            ("IGLL5--IGH", false, 6, 7, "chrX:9:+", "chr2:7:+", true, "", "GC", "AG"),
            ("DUX4--IGHV1", false, 0, 5, "chrM:50:+", "chrm:60:-", true, "[\"HaasMedCancer\"]", "?", "?"),
            ("D--ABL1", false, 1, 0, "chr10:5:+", "chr2:7:+", false, "[\"HaasMedCancer\"]", "gt", "ag"),
            ("G--IGHV1", true, 9, 5, "chr10:5:+", "chr1:100:-", true, "[\"Mitelman\"]", "GT", "TT"),
            ("E--F", false, 1, 5, "chrm:60:-", "chr2:70:-", false, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            ("ABL1--IGHV1", false, 2, 2, "chrm:60:-", "chrM:50:+", false, "", "GT", "AG"),
            ("A--IGH", true, 1, 0, "chr1:100:-", "chrm:60:-", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "CT", "AC"),
            ("CRLF2--IGHV1", true, 6, 5, "chrM:50:+", "chr2:7:+", false, "[\"NotMitelmanX\"]", "AA", "TT"),
            ("F--IGLL5", true, 0, 5, "chr1:100:-", "chr2:70:-", true, "[\"NotMitelmanX\"]", "GC", "AG"),
            ("CRLF2--KMT2A", false, 1, 7, "chrm:60:-", "chr1:100:+", false, "[\"Mitelman\"]", "GC", "AG"),
        },
        new (string, bool, int, int, string, string, bool, string, string, string)[]
        {
            ("ABL1--IGHV1", true, 2, 3, "chr1:100:+", "chrX:9:+", true, "[\"HaasMedCancer\"]", "?", "?"),
            ("TP53--KMT2A", true, 1, 1, "chrX:9:+", "chrX:9:+", false, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("KMT2A--ABL1", true, 3, 0, "chrM:50:+", "chr1:100:-", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "AA", "TT"),
            ("IGH--KMT2A", true, 1, 1, "chrX:9:+", "chr2:7:+", true, "[\"HaasMedCancer\"]", "?", "?"),
            ("IGKC--B", true, 2, 5, "chr1:100:+", "chrX:9:+", true, "[\"NotMitelmanX\"]", "AA", "TT"),
            ("B--H", true, 1, 1, "chr10:5:+", "chr10:5:+", false, "[\"NotMitelmanX\"]", "GT", "TT"),
            ("B--H", false, 4, 0, "chr10:5:+", "chrm:60:-", true, "[\"NotMitelmanX\"]", "gt", "ag"),
            ("KMT2A--C", false, 2, 1, "chr2:7:+", "chr1:100:-", true, "[\"NotMitelmanX\"]", "AT", "AC"),
            ("IGH--H", true, 6, 1, "chr1:100:-", "chr1:100:-", false, "[\"DGD_PARALOGS\"]", "gt", "ag"),
            ("IGHV1--E", true, 3, 1, "chr1:100:-", "chr1:100:-", false, "", "GT", "TT"),
            ("D--KMT2A", false, 2, 2, "chr2:70:-", "chr2:7:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "GC", "AG"),
            ("A--C", true, 1, 2, "chr1:100:-", "chr1:100:-", false, "", "gt", "ag"),
            ("TP53--D", false, 3, 1, "chr2:70:-", "chr1:100:-", true, "[\"DGD_PARALOGS\"]", "CT", "AC"),
            ("IGLL5--B", false, 9, 2, "chr10:5:+", "chr10:5:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "?", "?"),
            ("IGLL5--TP53", true, 2, 2, "chrM:50:+", "chrM:50:+", true, "0", "CT", "AC"),
            ("G--IGHV1", false, 0, 7, "chr2:70:-", "chr10:5:+", true, "[\"HaasMedCancer\"]", "GT", "TT"),
            ("IGHV1--IGKC", false, 9, 2, "chr2:7:+", "chr10:5:+", true, "", "GT", "AG"),
            ("G--IGLL5", false, 9, 5, "chr1:100:+", "chrm:60:-", false, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            ("G--F", false, 4, 7, "chr1:100:-", "chrM:50:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "?", "?"),
            ("D--H", false, 4, 5, "chr1:100:-", "chr1:100:-", true, "[\"NotMitelmanX\"]", "?", "?"),
            ("H--B", false, 3, 1, "chrX:9:+", "chr1:100:-", true, "[\"ChimerKB\",\"BodyMap\"]", "AA", "TT"),
            ("IGHV1--H", false, 3, 0, "chr2:70:-", "chrM:50:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "GC", "AG"),
            ("D--B", true, 2, 7, "chrX:9:+", "chrM:50:+", false, "[\"HaasMedCancer\"]", "AA", "TT"),
            ("HLA-A--D", true, 2, 1, "chrm:60:-", "chr1:100:-", true, "0", "GC", "AG"),
            ("IGLL5--ABL1", false, 4, 0, "chrM:50:+", "chrM:50:+", true, "[\"DGD_PARALOGS\"]", "GT", "TT"),
            ("MT-ND1--IGHV1", true, 4, 7, "chr10:5:+", "chr2:70:-", true, "", "CT", "AC"),
            ("IGHV1--F", false, 6, 0, "chr1:100:-", "chr2:7:+", true, "[\"NotMitelmanX\"]", "GC", "AG"),
            ("D--IGH", true, 0, 3, "chr1:100:-", "chrM:50:+", false, "", "GT", "TT"),
            ("KMT2A--F", true, 3, 7, "chrm:60:-", "chrM:50:+", true, "[\"HaasMedCancer\"]", "AA", "TT"),
            ("HLA-A--IGKC", false, 9, 2, "chrM:50:+", "chr1:100:+", false, "[\"HaasMedCancer\"]", "CT", "AC"),
            ("G--KMT2A", false, 3, 2, "chrm:60:-", "chrM:50:+", false, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "CT", "AC"),
            ("IGLL5--CRLF2", true, 1, 7, "chrX:9:+", "chr1:100:-", false, "0", "AT", "AC"),
            ("CRLF2--IGHV1", true, 4, 2, "chrM:50:+", "chr10:5:+", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GC", "AG"),
            ("G--IGLL5", false, 2, 3, "chr1:100:+", "chr10:5:+", true, "[\"ChimerKB\",\"BodyMap\"]", "GT", "AG"),
            ("C--F", true, 6, 2, "chr1:100:-", "chrX:9:+", true, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
            ("MT-ND1--BCR", false, 6, 7, "chr2:70:-", "chr1:100:+", false, "[\"NotMitelmanX\"]", "gt", "ag"),
            ("KMT2A--IGHV1", false, 3, 1, "chrX:9:+", "chrm:60:-", true, "[\"DGD_PARALOGS\"]", "gt", "ag"),
            ("DUX4--CRLF2", true, 2, 2, "chr1:100:-", "chrX:9:+", false, "[\"HaasMedCancer\"]", "AA", "TT"),
            ("C--HLA-A", false, 6, 0, "chr1:100:-", "chr2:70:-", false, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("C--IGLL5", false, 6, 0, "chr2:70:-", "chrX:9:+", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "CT", "AC"),
            ("B--IGH", false, 6, 2, "chrm:60:-", "chr2:70:-", false, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "?", "?"),
            ("F--KMT2A", false, 9, 1, "chrM:50:+", "chr2:7:+", true, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            ("IGHV1--IGKC", false, 4, 1, "chr2:70:-", "chr10:5:+", false, "", "gt", "ag"),
            ("D--CRLF2", false, 0, 3, "chr2:70:-", "chrX:9:+", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GT", "TT"),
            ("KMT2A--F", true, 3, 2, "chr1:100:+", "chrm:60:-", true, "[\"ChimerKB\",\"BodyMap\"]", "CT", "AC"),
        },
        new (string, bool, int, int, string, string, bool, string, string, string)[]
        {
            ("IGH--B", false, 2, 3, "chr10:5:+", "chr10:5:+", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "gt", "ag"),
            ("IGHV1--H", false, 4, 3, "chr2:70:-", "chrX:9:+", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "CT", "AC"),
            ("F--KMT2A", true, 6, 7, "chr10:5:+", "chrm:60:-", true, "", "?", "?"),
            ("B--F", false, 6, 7, "chrX:9:+", "chrX:9:+", true, "[\"ChimerKB\",\"BodyMap\"]", "GC", "AG"),
            ("ABL1--KMT2A", false, 6, 0, "chrX:9:+", "chrm:60:-", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "AT", "AC"),
            ("D--G", true, 6, 0, "chr2:7:+", "chrM:50:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "CT", "AC"),
            ("IGH--C", true, 4, 1, "chr1:100:-", "chrm:60:-", false, "[\"ChimerKB\",\"BodyMap\"]", "AT", "AC"),
            ("IGHV1--CRLF2", false, 2, 7, "chr10:5:+", "chr2:70:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "CT", "AC"),
            ("G--DUX4", false, 4, 2, "chr2:7:+", "chrX:9:+", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "AA", "TT"),
            ("MT-ND1--G", false, 6, 0, "chrX:9:+", "chr1:100:+", false, "[\"DGD_PARALOGS\"]", "GC", "AG"),
            ("G--C", true, 4, 7, "chrM:50:+", "chr1:100:+", false, "", "GC", "AG"),
            ("ABL1--CRLF2", false, 1, 3, "chr2:70:-", "chr1:100:+", true, "[\"HaasMedCancer\"]", "gt", "ag"),
            ("IGLL5--E", false, 3, 2, "chrM:50:+", "chr1:100:+", true, "0", "AA", "TT"),
            ("C--CRLF2", false, 6, 2, "chrm:60:-", "chrM:50:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "CT", "AC"),
            ("A--HLA-A", false, 1, 1, "chrm:60:-", "chr1:100:-", true, "[\"DGD_PARALOGS\"]", "AA", "TT"),
            ("IGKC--IGLL5", false, 1, 0, "chrX:9:+", "chr2:7:+", true, "0", "GC", "AG"),
            ("KMT2A--BCR", false, 4, 3, "chr10:5:+", "chrm:60:-", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "GT", "AG"),
            ("B--DUX4", true, 6, 0, "chrX:9:+", "chr1:100:-", true, "[\"ChimerKB\",\"BodyMap\"]", "?", "?"),
            ("MT-ND1--DUX4", true, 0, 7, "chrX:9:+", "chrM:50:+", false, "", "AT", "AC"),
            ("BCR--CRLF2", false, 0, 7, "chr1:100:+", "chrM:50:+", true, "[\"NotMitelmanX\"]", "GT", "TT"),
            ("F--HLA-A", false, 1, 7, "chrm:60:-", "chr2:7:+", true, "[\"ChimerKB\",\"BodyMap\"]", "GT", "AG"),
            ("H--A", true, 6, 0, "chr1:100:+", "chr1:100:-", false, "", "AT", "AC"),
            ("IGH--F", false, 1, 7, "chr1:100:-", "chr2:70:-", false, "[\"Mitelman\"]", "AT", "AC"),
            ("H--E", false, 2, 3, "chr2:7:+", "chrX:9:+", true, "[\"Mitelman\"]", "GT", "AG"),
            ("F--HLA-A", false, 9, 0, "chrX:9:+", "chrm:60:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GC", "AG"),
            ("DUX4--E", false, 6, 5, "chrX:9:+", "chrM:50:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "?", "?"),
            ("H--C", false, 0, 3, "chrM:50:+", "chr2:70:-", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GT", "AG"),
            ("CRLF2--IGHV1", false, 1, 3, "chr1:100:+", "chr1:100:-", true, "[\"Mitelman\"]", "GT", "TT"),
            ("G--KMT2A", false, 3, 0, "chr10:5:+", "chr1:100:+", true, "[\"ChimerKB\",\"BodyMap\"]", "gt", "ag"),
            ("F--KMT2A", false, 0, 1, "chrX:9:+", "chrM:50:+", false, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "CT", "AC"),
            ("IGH--CRLF2", false, 6, 7, "chr1:100:+", "chr2:7:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "GT", "TT"),
            ("TP53--IGHV1", true, 1, 1, "chr1:100:-", "chr2:7:+", true, "[\"Mitelman\"]", "GC", "AG"),
            ("MT-ND1--TP53", false, 9, 0, "chr2:7:+", "chrM:50:+", true, "", "CT", "AC"),
            ("B--D", false, 6, 0, "chrM:50:+", "chr1:100:+", false, "[\"HaasMedCancer\"]", "gt", "ag"),
            ("G--D", false, 0, 1, "chr10:5:+", "chr2:7:+", true, "[\"DGD_PARALOGS\"]", "gt", "ag"),
            ("IGKC--DUX4", false, 1, 2, "chr1:100:-", "chr1:100:-", true, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "GT", "TT"),
            ("C--IGH", true, 4, 3, "chr2:70:-", "chrM:50:+", false, "[\"INTRACHROMOSOMAL[chr1:2.00Mb]\"]", "gt", "ag"),
            ("F--HLA-A", true, 4, 0, "chrM:50:+", "chr1:100:+", true, "[\"ConjoinG\",\"Babiceanu_Normal\"]", "AT", "AC"),
            ("IGHV1--ABL1", true, 4, 5, "chr2:70:-", "chr10:5:+", true, "[\"DGD_PARALOGS\"]", "AT", "AC"),
            ("KMT2A--HLA-A", false, 2, 0, "chr1:100:-", "chr10:5:+", true, "[\"BodyMap\",\"GTEx_recurrent_StarF2019\"]", "GT", "AG"),
            ("TP53--BCR", true, 9, 1, "chr1:100:+", "chrM:50:+", true, "", "AT", "AC"),
            ("CRLF2--IGHV1", false, 2, 5, "chrm:60:-", "chr1:100:-", false, "", "GC", "AG"),
            ("IGH--H", true, 1, 5, "chr1:100:-", "chrM:50:+", true, "[\"ChimerKB\",\"BodyMap\"]", "GT", "TT"),
            ("E--KMT2A", false, 2, 1, "chr10:5:+", "chrM:50:+", true, "[\"HaasMedCancer\"]", "GT", "TT"),
            ("IGHV1--IGKC", true, 6, 1, "chrM:50:+", "chr2:7:+", true, "[\"HaasMedCancer\"]", "AT", "AC"),
        },
    };

    private static readonly (int Set, int MinJ, int MinSum, int MinSpan, bool RequireLdas, bool Single, int MaxProm, int MinPct, long Total, double MinFfpm, bool Annot, bool Rt, string Expected)[] PerlOrderExpected =
    {
        (0, 1, 2, 5, true, true, 10, 20, 0L, 0, true, true, "IGKC--E|chr10:5:+|chrX:9:+|9|5;D--CRLF2|chrX:9:+|chr10:5:+|9|5;IGHV1--DUX4|chr10:5:+|chrM:50:+|6|0;KMT2A--CRLF2|chrm:60:-|chrm:60:-|6|2;CRLF2--E|chr2:70:-|chrM:50:+|6|2;B--H|chr1:100:-|chr2:7:+|3|3;IGH--E|chrM:50:+|chrX:9:+|3|7;IGLL5--C|chr1:100:+|chr1:100:-|2|0;ABL1--C|chr1:100:+|chr2:70:-|1|5"),
        (0, 0, 1, 1, false, false, 10, 20, 1000000L, 0.1, true, true, "IGKC--E|chr10:5:+|chrX:9:+|9|5|14;D--CRLF2|chrX:9:+|chr10:5:+|9|5|14;IGHV1--DUX4|chr10:5:+|chrM:50:+|6|0|6;KMT2A--CRLF2|chrm:60:-|chrm:60:-|6|2|8;CRLF2--E|chr2:70:-|chrM:50:+|6|2|8;CRLF2--IGH|chrX:9:+|chr10:5:+|6|3|9;BCR--MT-ND1|chr2:70:-|chr2:70:-|3|0|3;BCR--KMT2A|chrM:50:+|chrM:50:+|3|2|5;TP53--DUX4|chrm:60:-|chrM:50:+|3|3|6;B--H|chr1:100:-|chr2:7:+|3|3|6;IGH--E|chrM:50:+|chrX:9:+|3|7|10;IGLL5--C|chr1:100:+|chr1:100:-|2|0|2;ABL1--C|chr1:100:+|chr2:70:-|1|5|6;DUX4--G|chrX:9:+|chrM:50:+|0|3|3"),
        (0, 1, 2, 5, true, true, 3, 20, 2000000L, 2, true, true, "IGKC--E|chr10:5:+|chrX:9:+|9|5|7;B--H|chr1:100:-|chr2:7:+|3|3|3;IGH--E|chrM:50:+|chrX:9:+|3|7|5;ABL1--C|chr1:100:+|chr2:70:-|1|5|3"),
        (0, 0, 2, 2, true, true, 2, 50, 0L, 0, false, true, "DUX4--B|chrM:50:+|chrM:50:+|9|2;DUX4--B|chrm:60:-|chrM:50:+|6|7;BCR--A|chr2:7:+|chr10:5:+|2|2;H--G|chrX:9:+|chrm:60:-|2|7"),
        (0, 1, 2, 5, true, false, 10, 20, 500000L, 5, true, false, "D--CRLF2|chrX:9:+|chr10:5:+|9|5|28;IGKC--E|chr10:5:+|chrX:9:+|9|5|28;C--F|chrX:9:+|chr10:5:+|6|7|26;CRLF2--IGH|chrX:9:+|chr10:5:+|6|3|18;CRLF2--E|chr2:70:-|chrM:50:+|6|2|16;KMT2A--CRLF2|chrm:60:-|chrm:60:-|6|2|16;IGHV1--DUX4|chr10:5:+|chrM:50:+|6|0|12;C--H|chr10:5:+|chr2:70:-|4|3|14;IGH--E|chrM:50:+|chrX:9:+|3|7|20;B--H|chr1:100:-|chr2:7:+|3|3|12;TP53--DUX4|chrm:60:-|chrM:50:+|3|3|12;BCR--KMT2A|chrM:50:+|chrM:50:+|3|2|10;G--TP53|chr2:7:+|chrX:9:+|3|2|10;KMT2A--IGLL5|chr1:100:-|chr1:100:-|2|5|14;BCR--MT-ND1|chr2:70:-|chr2:70:-|3|0|6;ABL1--C|chr1:100:+|chr2:70:-|1|5|12;TP53--F|chr2:7:+|chrX:9:+|1|3|8;B--TP53|chr1:100:+|chr2:7:+|1|2|6"),
        (0, 0, 1, 1, false, false, 10, 20, 100000L, 0.1, false, false, "D--CRLF2|chrX:9:+|chr10:5:+|9|5|140;IGKC--E|chr10:5:+|chrX:9:+|9|5|140;DUX4--B|chrM:50:+|chrM:50:+|9|2|110;C--F|chrX:9:+|chr10:5:+|6|7|130;DUX4--B|chrm:60:-|chrM:50:+|6|7|130;IGKC--BCR|chr2:70:-|chr2:7:+|6|5|110;IGKC--IGLL5|chr2:7:+|chr1:100:+|6|5|110;CRLF2--IGH|chrX:9:+|chr10:5:+|6|3|90;DUX4--ABL1|chr2:70:-|chr2:70:-|6|3|90;CRLF2--E|chr2:70:-|chrM:50:+|6|2|80;KMT2A--CRLF2|chrm:60:-|chrm:60:-|6|2|80;IGHV1--DUX4|chr10:5:+|chrM:50:+|6|0|60;TP53--DUX4|chrm:60:-|chr2:70:-|6|0|60;C--H|chr10:5:+|chr2:70:-|4|3|70;D--IGKC|chr10:5:+|chrM:50:+|3|7|100;IGH--E|chrM:50:+|chrX:9:+|3|7|100;ABL1--IGH|chrM:50:+|chr1:100:-|4|2|60;D--TP53|chr1:100:+|chr10:5:+|3|5|80;CRLF2--IGHV1|chr10:5:+|chr2:7:+|4|0|40;B--H|chr1:100:-|chr2:7:+|3|3|60;H--G|chrX:9:+|chrm:60:-|2|7|90;TP53--DUX4|chrm:60:-|chrM:50:+|3|3|60;BCR--KMT2A|chrM:50:+|chrM:50:+|3|2|50;G--TP53|chr2:7:+|chrX:9:+|3|2|50;IGH--CRLF2|chr1:100:+|chrM:50:+|3|1|40;KMT2A--IGLL5|chr1:100:-|chr1:100:-|2|5|70;BCR--MT-ND1|chr2:70:-|chr2:70:-|3|0|30;TP53--MT-ND1|chr2:70:-|chrm:60:-|1|7|80;BCR--A|chr2:7:+|chr10:5:+|2|2|40;F--G|chrM:50:+|chrm:60:-|2|2|40;ABL1--C|chr1:100:+|chr2:70:-|1|5|60;IGLL5--C|chr1:100:+|chr1:100:-|2|0|20;TP53--F|chr2:7:+|chrX:9:+|1|3|40;B--TP53|chr1:100:+|chr2:7:+|1|2|30;E--F|chrm:60:-|chrM:50:+|1|2|30;DUX4--G|chrX:9:+|chrM:50:+|0|3|30"),
        (1, 1, 2, 5, true, true, 10, 20, 0L, 0, true, true, "TP53--IGH|chr2:70:-|chrX:9:+|9|0;MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2;G--IGHV1|chr10:5:+|chr1:100:-|9|5;CRLF2--IGHV1|chrX:9:+|chr1:100:+|6|1;TP53--DUX4|chrm:60:-|chrX:9:+|6|2;IGH--CRLF2|chr1:100:+|chrM:50:+|6|5;CRLF2--IGHV1|chrM:50:+|chr2:7:+|6|5;TP53--IGH|chr1:100:-|chrX:9:+|6|7;TP53--DUX4|chr2:70:-|chr1:100:-|6|7;IGH--A|chr1:100:+|chr2:70:-|2|1;B--ABL1|chrm:60:-|chr1:100:-|1|3;E--F|chrm:60:-|chr2:70:-|1|5;CRLF2--KMT2A|chrm:60:-|chr1:100:+|1|7;CRLF2--H|chr1:100:+|chr10:5:+|1|7"),
        (1, 0, 1, 1, false, false, 10, 20, 1000000L, 0.1, true, true, "TP53--IGH|chr2:70:-|chrX:9:+|9|0|9;MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2|11;G--IGHV1|chr10:5:+|chr1:100:-|9|5|14;CRLF2--IGHV1|chrX:9:+|chr1:100:+|6|1|7;TP53--DUX4|chrm:60:-|chrX:9:+|6|2|8;TP53--DUX4|chr2:7:+|chrm:60:-|6|3|9;IGH--CRLF2|chr1:100:+|chrM:50:+|6|5|11;CRLF2--IGHV1|chrM:50:+|chr2:7:+|6|5|11;TP53--IGH|chr1:100:-|chrX:9:+|6|7|13;TP53--DUX4|chr2:70:-|chr1:100:-|6|7|13;IGH--A|chr1:100:+|chr2:70:-|2|1|3;D--ABL1|chr10:5:+|chr2:7:+|1|0|1;B--ABL1|chrm:60:-|chr1:100:-|1|3|4;E--F|chrm:60:-|chr2:70:-|1|5|6;CRLF2--KMT2A|chrm:60:-|chr1:100:+|1|7|8;CRLF2--H|chr1:100:+|chr10:5:+|1|7|8;DUX4--IGHV1|chrM:50:+|chrm:60:-|0|5|5;A--B|chr1:100:+|chr2:7:+|0|5|5"),
        (1, 1, 2, 5, true, true, 3, 20, 2000000L, 2, true, true, "MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2|5.5;TP53--DUX4|chrm:60:-|chrX:9:+|6|2|4;TP53--DUX4|chr2:70:-|chr1:100:-|6|7|6.5;B--ABL1|chrm:60:-|chr1:100:-|1|3|2;E--F|chrm:60:-|chr2:70:-|1|5|3"),
        (1, 0, 2, 2, true, true, 2, 50, 0L, 0, false, true, "D--E|chrX:9:+|chrm:60:-|9|0;MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2;IGKC--A|chr2:7:+|chrm:60:-|9|5;TP53--DUX4|chrm:60:-|chrX:9:+|6|2;TP53--DUX4|chr2:70:-|chr1:100:-|6|7;E--F|chrm:60:-|chr2:70:-|1|5;DUX4--C|chrM:50:+|chr10:5:+|0|2;BCR--H|chr10:5:+|chr1:100:+|0|5"),
        (1, 1, 2, 5, true, false, 10, 20, 500000L, 5, true, false, "G--IGHV1|chr10:5:+|chr1:100:-|9|5|28;MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2|22;TP53--IGH|chr2:70:-|chrX:9:+|9|0|18;TP53--DUX4|chr2:70:-|chr1:100:-|6|7|26;TP53--IGH|chr1:100:-|chrX:9:+|6|7|26;CRLF2--IGHV1|chrM:50:+|chr2:7:+|6|5|22;IGH--CRLF2|chr1:100:+|chrM:50:+|6|5|22;TP53--DUX4|chr2:7:+|chrm:60:-|6|3|18;TP53--DUX4|chrm:60:-|chrX:9:+|6|2|16;CRLF2--IGHV1|chrX:9:+|chr1:100:+|6|1|14;CRLF2--H|chr1:100:+|chr10:5:+|1|7|16;CRLF2--KMT2A|chrm:60:-|chr1:100:+|1|7|16;E--F|chrm:60:-|chr2:70:-|1|5|12;IGH--A|chr1:100:+|chr2:70:-|2|1|6;B--ABL1|chrm:60:-|chr1:100:-|1|3|8"),
        (1, 0, 1, 1, false, false, 10, 20, 100000L, 0.1, false, false, "G--IGHV1|chr10:5:+|chr1:100:-|9|5|140;IGKC--A|chr2:7:+|chrm:60:-|9|5|140;CRLF2--A|chrX:9:+|chrM:50:+|9|2|110;MT-ND1--ABL1|chr2:7:+|chr1:100:-|9|2|110;D--E|chrX:9:+|chrm:60:-|9|0|90;HLA-A--IGKC|chr2:70:-|chrX:9:+|9|0|90;TP53--IGH|chr2:70:-|chrX:9:+|9|0|90;IGHV1--IGKC|chr10:5:+|chrM:50:+|6|7|130;IGLL5--IGH|chrX:9:+|chr2:7:+|6|7|130;TP53--DUX4|chr2:70:-|chr1:100:-|6|7|130;TP53--IGH|chr1:100:-|chrX:9:+|6|7|130;CRLF2--IGHV1|chrM:50:+|chr2:7:+|6|5|110;IGH--CRLF2|chr1:100:+|chrM:50:+|6|5|110;TP53--DUX4|chr2:7:+|chrm:60:-|6|3|90;A--CRLF2|chrM:50:+|chrm:60:-|6|2|80;TP53--DUX4|chrm:60:-|chrX:9:+|6|2|80;CRLF2--IGHV1|chrX:9:+|chr1:100:+|6|1|70;CRLF2--IGHV1|chrM:50:+|chrM:50:+|4|2|60;A--D|chrM:50:+|chrm:60:-|4|1|50;CRLF2--H|chr1:100:+|chr10:5:+|1|7|80;CRLF2--KMT2A|chrm:60:-|chr1:100:+|1|7|80;A--D|chr1:100:-|chr2:70:-|2|2|40;ABL1--IGHV1|chrm:60:-|chrM:50:+|2|2|40;D--F|chrX:9:+|chr1:100:-|1|5|60;E--F|chrm:60:-|chr2:70:-|1|5|60;IGH--A|chr1:100:+|chr2:70:-|2|1|30;IGH--CRLF2|chr1:100:-|chr10:5:+|2|0|20;B--ABL1|chrm:60:-|chr1:100:-|1|3|40;BCR--TP53|chr1:100:+|chr10:5:+|0|7|70;IGHV1--BCR|chr1:100:+|chrm:60:-|1|3|40;A--B|chr1:100:+|chr2:7:+|0|5|50;BCR--DUX4|chr1:100:+|chrm:60:-|0|5|50;BCR--H|chr10:5:+|chr1:100:+|0|5|50;DUX4--IGHV1|chrM:50:+|chrm:60:-|0|5|50;D--ABL1|chr10:5:+|chr2:7:+|1|0|10;TP53--D|chrM:50:+|chr10:5:+|1|0|10;DUX4--C|chrM:50:+|chr10:5:+|0|2|20"),
        (2, 1, 2, 5, true, true, 10, 20, 0L, 0, true, true, "F--KMT2A|chrM:50:+|chr2:7:+|9|1;HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2;G--IGLL5|chr1:100:+|chrm:60:-|9|5;IGHV1--F|chr1:100:-|chr2:7:+|6|0;C--F|chr1:100:-|chrX:9:+|6|2;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7;B--H|chr10:5:+|chrm:60:-|4|0;MT-ND1--IGHV1|chr10:5:+|chr2:70:-|4|7;H--B|chrX:9:+|chr1:100:-|3|1;KMT2A--C|chr2:7:+|chr1:100:-|2|1;D--KMT2A|chr2:70:-|chr2:7:+|2|2;G--IGLL5|chr1:100:+|chr10:5:+|2|3"),
        (2, 0, 1, 1, false, false, 10, 20, 1000000L, 0.1, true, true, "F--KMT2A|chrM:50:+|chr2:7:+|9|1|10;HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2|11;G--IGLL5|chr1:100:+|chrm:60:-|9|5|14;IGHV1--F|chr1:100:-|chr2:7:+|6|0|6;C--F|chr1:100:-|chrX:9:+|6|2|8;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7|13;B--H|chr10:5:+|chrm:60:-|4|0|4;MT-ND1--IGHV1|chr10:5:+|chr2:70:-|4|7|11;IGHV1--E|chr1:100:-|chr1:100:-|3|1|4;H--B|chrX:9:+|chr1:100:-|3|1|4;KMT2A--F|chr1:100:+|chrm:60:-|3|2|5;KMT2A--F|chrm:60:-|chrM:50:+|3|7|10;KMT2A--C|chr2:7:+|chr1:100:-|2|1|3;D--KMT2A|chr2:70:-|chr2:7:+|2|2|4;G--IGLL5|chr1:100:+|chr10:5:+|2|3|5;G--IGHV1|chr2:70:-|chr10:5:+|0|7|7"),
        (2, 1, 2, 5, true, true, 3, 20, 2000000L, 2, true, true, "HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2|5.5;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7|6.5;B--H|chr10:5:+|chrm:60:-|4|0|2;H--B|chrX:9:+|chr1:100:-|3|1|2"),
        (2, 0, 2, 2, true, true, 2, 50, 0L, 0, false, true, "HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2;G--IGLL5|chr1:100:+|chrm:60:-|9|5;B--IGH|chrm:60:-|chr2:70:-|6|2;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7"),
        (2, 1, 2, 5, true, false, 10, 20, 500000L, 5, true, false, "G--IGLL5|chr1:100:+|chrm:60:-|9|5|28;HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2|22;IGLL5--B|chr10:5:+|chr10:5:+|9|2|22;F--KMT2A|chrM:50:+|chr2:7:+|9|1|20;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7|26;C--F|chr1:100:-|chrX:9:+|6|2|16;IGHV1--F|chr1:100:-|chr2:7:+|6|0|12;MT-ND1--IGHV1|chr10:5:+|chr2:70:-|4|7|22;D--H|chr1:100:-|chr1:100:-|4|5|18;KMT2A--F|chrm:60:-|chrM:50:+|3|7|20;B--H|chr10:5:+|chrm:60:-|4|0|8;KMT2A--F|chr1:100:+|chrm:60:-|3|2|10;H--B|chrX:9:+|chr1:100:-|3|1|8;IGHV1--E|chr1:100:-|chr1:100:-|3|1|8;G--IGLL5|chr1:100:+|chr10:5:+|2|3|10;D--KMT2A|chr2:70:-|chr2:7:+|2|2|8;KMT2A--C|chr2:7:+|chr1:100:-|2|1|6"),
        (2, 0, 1, 1, false, false, 10, 20, 100000L, 0.1, false, false, "G--IGLL5|chr1:100:+|chrm:60:-|9|5|140;HLA-A--IGKC|chrM:50:+|chr1:100:+|9|2|110;IGHV1--IGKC|chr2:7:+|chr10:5:+|9|2|110;IGLL5--B|chr10:5:+|chr10:5:+|9|2|110;F--KMT2A|chrM:50:+|chr2:7:+|9|1|100;MT-ND1--BCR|chr2:70:-|chr1:100:+|6|7|130;B--IGH|chrm:60:-|chr2:70:-|6|2|80;C--F|chr1:100:-|chrX:9:+|6|2|80;IGH--H|chr1:100:-|chr1:100:-|6|1|70;C--HLA-A|chr1:100:-|chr2:70:-|6|0|60;C--IGLL5|chr2:70:-|chrX:9:+|6|0|60;IGHV1--F|chr1:100:-|chr2:7:+|6|0|60;G--F|chr1:100:-|chrM:50:+|4|7|110;MT-ND1--IGHV1|chr10:5:+|chr2:70:-|4|7|110;D--H|chr1:100:-|chr1:100:-|4|5|90;KMT2A--F|chrm:60:-|chrM:50:+|3|7|100;CRLF2--IGHV1|chrM:50:+|chr10:5:+|4|2|60;IGHV1--IGKC|chr2:70:-|chr10:5:+|4|1|50;B--H|chr10:5:+|chrm:60:-|4|0|40;IGLL5--ABL1|chrM:50:+|chrM:50:+|4|0|40;G--KMT2A|chrm:60:-|chrM:50:+|3|2|50;KMT2A--F|chr1:100:+|chrm:60:-|3|2|50;H--B|chrX:9:+|chr1:100:-|3|1|40;IGHV1--E|chr1:100:-|chr1:100:-|3|1|40;KMT2A--IGHV1|chrX:9:+|chrm:60:-|3|1|40;TP53--D|chr2:70:-|chr1:100:-|3|1|40;IGHV1--H|chr2:70:-|chrM:50:+|3|0|30;KMT2A--ABL1|chrM:50:+|chr1:100:-|3|0|30;G--IGLL5|chr1:100:+|chr10:5:+|2|3|50;D--KMT2A|chr2:70:-|chr2:7:+|2|2|40;KMT2A--C|chr2:7:+|chr1:100:-|2|1|30;G--IGHV1|chr2:70:-|chr10:5:+|0|7|70;D--CRLF2|chr2:70:-|chrX:9:+|0|3|30"),
        (3, 1, 2, 5, true, true, 10, 20, 0L, 0, true, true, "B--DUX4|chrX:9:+|chr1:100:-|6|0;IGHV1--IGKC|chrM:50:+|chr2:7:+|6|1;IGH--CRLF2|chr1:100:+|chr2:7:+|6|7;B--F|chrX:9:+|chrX:9:+|6|7;IGH--C|chr1:100:-|chrm:60:-|4|1;G--DUX4|chr2:7:+|chrX:9:+|4|2;G--KMT2A|chr10:5:+|chr1:100:+|3|0;E--KMT2A|chr10:5:+|chrM:50:+|2|1;IGKC--DUX4|chr1:100:-|chr1:100:-|1|2;CRLF2--IGHV1|chr1:100:+|chr1:100:-|1|3;ABL1--CRLF2|chr2:70:-|chr1:100:+|1|3;IGH--F|chr1:100:-|chr2:70:-|1|7;F--HLA-A|chrm:60:-|chr2:7:+|1|7"),
        (3, 0, 1, 1, false, false, 10, 20, 1000000L, 0.1, true, true, "H--A|chr1:100:+|chr1:100:-|6|0|6;B--DUX4|chrX:9:+|chr1:100:-|6|0|6;B--D|chrM:50:+|chr1:100:+|6|0|6;IGHV1--IGKC|chrM:50:+|chr2:7:+|6|1|7;IGH--CRLF2|chr1:100:+|chr2:7:+|6|7|13;B--F|chrX:9:+|chrX:9:+|6|7|13;IGH--C|chr1:100:-|chrm:60:-|4|1|5;G--DUX4|chr2:7:+|chrX:9:+|4|2|6;G--KMT2A|chr10:5:+|chr1:100:+|3|0|3;E--KMT2A|chr10:5:+|chrM:50:+|2|1|3;H--E|chr2:7:+|chrX:9:+|2|3|5;IGKC--DUX4|chr1:100:-|chr1:100:-|1|2|3;CRLF2--IGHV1|chr1:100:+|chr1:100:-|1|3|4;ABL1--CRLF2|chr2:70:-|chr1:100:+|1|3|4;IGH--F|chr1:100:-|chr2:70:-|1|7|8;F--HLA-A|chrm:60:-|chr2:7:+|1|7|8"),
        (3, 1, 2, 5, true, true, 3, 20, 2000000L, 2, true, true, "B--F|chrX:9:+|chrX:9:+|6|7|6.5;F--HLA-A|chrm:60:-|chr2:7:+|1|7|4"),
        (3, 0, 2, 2, true, true, 2, 50, 0L, 0, false, true, "TP53--BCR|chr1:100:+|chrM:50:+|9|1;DUX4--E|chrX:9:+|chrM:50:+|6|5;G--DUX4|chr2:7:+|chrX:9:+|4|2;KMT2A--BCR|chr10:5:+|chrm:60:-|4|3"),
        (3, 1, 2, 5, true, false, 10, 20, 500000L, 5, true, false, "B--F|chrX:9:+|chrX:9:+|6|7|26;IGH--CRLF2|chr1:100:+|chr2:7:+|6|7|26;IGHV1--IGKC|chrM:50:+|chr2:7:+|6|1|14;B--DUX4|chrX:9:+|chr1:100:-|6|0|12;G--DUX4|chr2:7:+|chrX:9:+|4|2|12;IGH--C|chr1:100:-|chrm:60:-|4|1|10;G--KMT2A|chr10:5:+|chr1:100:+|3|0|6;F--HLA-A|chrm:60:-|chr2:7:+|1|7|16;H--E|chr2:7:+|chrX:9:+|2|3|10;IGH--F|chr1:100:-|chr2:70:-|1|7|16;E--KMT2A|chr10:5:+|chrM:50:+|2|1|6;ABL1--CRLF2|chr2:70:-|chr1:100:+|1|3|8;CRLF2--IGHV1|chr1:100:+|chr1:100:-|1|3|8;IGKC--DUX4|chr1:100:-|chr1:100:-|1|2|6"),
        (3, 0, 1, 1, false, false, 10, 20, 100000L, 0.1, false, false, "TP53--BCR|chr1:100:+|chrM:50:+|9|1|100;F--HLA-A|chrX:9:+|chrm:60:-|9|0|90;MT-ND1--TP53|chr2:7:+|chrM:50:+|9|0|90;B--F|chrX:9:+|chrX:9:+|6|7|130;F--KMT2A|chr10:5:+|chrm:60:-|6|7|130;IGH--CRLF2|chr1:100:+|chr2:7:+|6|7|130;DUX4--E|chrX:9:+|chrM:50:+|6|5|110;C--CRLF2|chrm:60:-|chrM:50:+|6|2|80;IGHV1--IGKC|chrM:50:+|chr2:7:+|6|1|70;ABL1--KMT2A|chrX:9:+|chrm:60:-|6|0|60;B--D|chrM:50:+|chr1:100:+|6|0|60;B--DUX4|chrX:9:+|chr1:100:-|6|0|60;D--G|chr2:7:+|chrM:50:+|6|0|60;H--A|chr1:100:+|chr1:100:-|6|0|60;MT-ND1--G|chrX:9:+|chr1:100:+|6|0|60;G--C|chrM:50:+|chr1:100:+|4|7|110;IGHV1--ABL1|chr2:70:-|chr10:5:+|4|5|90;C--IGH|chr2:70:-|chrM:50:+|4|3|70;IGHV1--H|chr2:70:-|chrX:9:+|4|3|70;KMT2A--BCR|chr10:5:+|chrm:60:-|4|3|70;G--DUX4|chr2:7:+|chrX:9:+|4|2|60;IGH--C|chr1:100:-|chrm:60:-|4|1|50;F--HLA-A|chrM:50:+|chr1:100:+|4|0|40;IGHV1--CRLF2|chr10:5:+|chr2:70:-|2|7|90;IGLL5--E|chrM:50:+|chr1:100:+|3|2|50;CRLF2--IGHV1|chrm:60:-|chr1:100:-|2|5|70;G--KMT2A|chr10:5:+|chr1:100:+|3|0|30;F--HLA-A|chrm:60:-|chr2:7:+|1|7|80;H--E|chr2:7:+|chrX:9:+|2|3|50;IGH--B|chr10:5:+|chr10:5:+|2|3|50;IGH--F|chr1:100:-|chr2:70:-|1|7|80;E--KMT2A|chr10:5:+|chrM:50:+|2|1|30;KMT2A--HLA-A|chr1:100:-|chr10:5:+|2|0|20;ABL1--CRLF2|chr2:70:-|chr1:100:+|1|3|40;BCR--CRLF2|chr1:100:+|chrM:50:+|0|7|70;CRLF2--IGHV1|chr1:100:+|chr1:100:-|1|3|40;IGKC--DUX4|chr1:100:-|chr1:100:-|1|2|30;A--HLA-A|chrm:60:-|chr1:100:-|1|1|20;IGKC--IGLL5|chrX:9:+|chr2:7:+|1|0|10;H--C|chrM:50:+|chr2:70:-|0|3|30;F--KMT2A|chrX:9:+|chrM:50:+|0|1|10;G--D|chr10:5:+|chr2:7:+|0|1|10"),
    };

    [Test]
    public void ExamineFusionPrediction_MatchesPerlAnnotFilterRule()
    {
        Assert.Multiple(() =>
        {
            foreach (var c in PerlAnnotCases)
            {
                string? annots = c.Annots == "UNDEF" ? null : c.Annots;
                string? left = c.Left == "UNDEF" ? null : c.Left;
                string? right = c.Right == "UNDEF" ? null : c.Right;
                string actual = OncologyAnalyzer.ExamineFusionPrediction(c.Name, annots, left, right) ?? "PASS";
                Assert.That(actual, Is.EqualTo(c.Expected), $"{c.Name} | {c.Annots} | {c.Left} | {c.Right}");
            }
        });
    }

    [Test]
    public void FilterLikelyRtArtifacts_MatchesPerlFilterLikelyRtArtifacts()
    {
        Assert.Multiple(() =>
        {
            int g = 0;
            foreach (var (rows, expected) in PerlRtGroups)
            {
                var items = rows.Select(r =>
                {
                    string[] genes = r.Name.Split("--");
                    return (r.Id, r.J, Cand: new Candidate(genes[0], genes[1], r.J, 0, 0, Annotations: r.Annots, LeftBreakDinuc: r.L, RightBreakDinuc: r.R));
                }).ToList();
                var kept = OncologyAnalyzer.FilterLikelyRtArtifacts(items, x => x.Cand, x => x.J);
                Assert.That(string.Join(",", kept.Select(x => x.Id)), Is.EqualTo(expected), $"group {g++}");
            }
        });
    }

    [Test]
    public void DetectFusions_MatchesStarFusionPerlPipelineOrder_BlastPromiscuitySortsAnnotationRtFfpm()
    {
        Assert.Multiple(() =>
        {
            foreach (var e in PerlOrderExpected)
            {
                var candidates = PerlOrderRows[e.Set].Select(r =>
                {
                    string[] genes = r.Name.Split("--");
                    return new Candidate(genes[0], genes[1], r.J, 0, r.S, NonReferenceSplice: r.NonRef, LargeAnchorSupport: r.Ldas,
                        LeftBreakpoint: r.Left, RightBreakpoint: r.Right, Annotations: r.Annots, LeftBreakDinuc: r.L, RightBreakDinuc: r.R);
                }).ToArray();
                var options = new OncologyAnalyzer.FusionFilterOptions(
                    TotalRnaSeqFragments: e.Total, MinFfpm: e.MinFfpm, MaxPromiscuity: e.MaxProm, MinPctDominantPromiscuity: e.MinPct,
                    RequireLdas: e.RequireLdas, SingleFusionPerBreakpoint: e.Single, ApplyAnnotationFilter: e.Annot, ApplyRtArtifactFilter: e.Rt);
                var calls = OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds(e.MinJ, e.MinSum, e.MinSpan), options);
                string actual = string.Join(";", calls.Select(c =>
                    $"{c.Gene5Prime}--{c.Gene3Prime}|{c.LeftBreakpoint}|{c.RightBreakpoint}|{c.JunctionReads}|{c.DiscordantMates}"));
                string expected = string.Join(";", e.Expected.Split(';', StringSplitOptions.RemoveEmptyEntries)
                    .Select(x => string.Join("|", x.Split('|').Take(5))));
                string context = $"set={e.Set} minJ={e.MinJ} minSum={e.MinSum} minSpan={e.MinSpan} ldas={e.RequireLdas} single={e.Single} prom={e.MaxProm}/{e.MinPct} N={e.Total} minFfpm={e.MinFfpm} annot={e.Annot} rt={e.Rt}";
                Assert.That(actual, Is.EqualTo(expected), context);
                if (e.Total > 0)
                {
                    double[] ffpm = e.Expected.Split(';', StringSplitOptions.RemoveEmptyEntries)
                        .Select(x => double.Parse(x.Split('|')[5], CultureInfo.InvariantCulture)).ToArray();
                    Assert.That(calls.Select(c => c.Ffpm).ToArray(), Is.EqualTo(ffpm).Within(1e-9), context);
                }
            }
        });
    }

    [Test]
    public void DetectFusions_AnnotationFilter_DropsRedHerringsAndNameRules_FreePassRetains_CanBeDisabled()
    {
        var plain = new Candidate("A", "B", 3, 0, 2);
        var herring = new Candidate("C", "D", 3, 0, 2, Annotations: "[\"BodyMap\"]");
        var rescued = new Candidate("E", "F", 3, 0, 2, Annotations: "[\"BodyMap\",\"Mitelman\"]");
        var hla = new Candidate("HLA-A", "G", 3, 0, 2);
        var ig = new Candidate("IGHV1", "IGKC", 3, 0, 2);
        var chrM = new Candidate("H", "I", 3, 0, 2, LeftBreakpoint: "chrM:10:+", RightBreakpoint: "chr1:5:+");
        var all = new[] { plain, herring, rescued, hla, ig, chrM };
        Assert.That(OncologyAnalyzer.DetectFusions(all).Select(c => c.Gene5Prime).OrderBy(x => x), Is.EqualTo(new[] { "A", "E" }));
        var off = new OncologyAnalyzer.FusionFilterOptions(ApplyAnnotationFilter: false);
        Assert.That(OncologyAnalyzer.DetectFusions(all, null, off), Has.Count.EqualTo(6));
    }

    [Test]
    public void DetectFusions_RtArtifactFilter_DropsNonCanonicalDinucleotides_AndSkipsWhenNoneSupplied()
    {
        var canonical = new Candidate("A", "B", 4, 0, 0, LargeAnchorSupport: true, LeftBreakDinuc: "gt", RightBreakDinuc: "ag");
        var artifact = new Candidate("C", "D", 6, 0, 0, LargeAnchorSupport: true, LeftBreakDinuc: "AA", RightBreakDinuc: "TT");
        var noInfo = new Candidate("E", "F", 5, 0, 0, LargeAnchorSupport: true);
        var calls = OncologyAnalyzer.DetectFusions(new[] { artifact, canonical, noInfo });
        Assert.That(calls.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "E", "A" }), "J descending (RT sort), artifact dropped, undetermined kept");
        var off = new OncologyAnalyzer.FusionFilterOptions(ApplyRtArtifactFilter: false);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { artifact, canonical, noInfo }, null, off).Select(c => c.Gene5Prime),
            Is.EqualTo(new[] { "C", "E", "A" }));
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { noInfo, canonical with { LeftBreakDinuc = null, RightBreakDinuc = null } }), Has.Count.EqualTo(2));
    }

    #endregion
}
