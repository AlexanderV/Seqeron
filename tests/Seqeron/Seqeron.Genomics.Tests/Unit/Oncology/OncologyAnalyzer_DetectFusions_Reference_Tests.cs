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
                Assert.That(actual, Is.EqualTo(e.Expected),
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
}
