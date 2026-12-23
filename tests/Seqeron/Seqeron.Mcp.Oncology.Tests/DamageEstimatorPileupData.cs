// MCP-ONCO-001 - shared input data of the oncology MCP delegation fixtures: the ONCO-ARTIFACT-001 R3
// synthetic read-1 / read-2 `samtools mpileup -O -s` tracks whose damage rows were printed by the reference
// implementation Ettwiller/Damage-estimator `estimate_damage.pl` (the oracle of `estimate_oxidative_damage`).
// Evidence: docs/Evidence/ONCO-ARTIFACT-001-Evidence.md (dataset of R3), docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-ARTIFACT-001.md R3; tests/TestSpecs/MCP-ONCO-001.md row D086
// Source: Ettwiller Damage-estimator (reference implementation of the GIV score); https://github.com/Ettwiller/Damage-estimator
// Source: Chen L. et al. (2017), Science 355:752-756, "DNA damage is a pervasive cause of sequencing errors";
//   https://www.science.org/doi/10.1126/science.aai8690
// Transcribed unchanged from the ONCO-ARTIFACT-001 dataset; no value here comes from running this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// The two synthetic mpileup tracks of the ONCO-ARTIFACT-001 Damage-estimator oracle (R3).
/// </summary>
internal static class DamageEstimatorPileupData
{
    /// <summary>Read-1 mpileup lines (<c>samtools mpileup -O -s</c>).</summary>
    public static string[] Read1Mpileup() =>
    [
        "chr1\t1\tg\t14\t^-.A.^5.^]....At^5.t.$T$\t??I@@?555?D@?@\tIIIIIIIIIIIIII\t77,67,11,4,50,7,73,40,18,58,28,3,28,50",
        "chr1\t2\tg\t18\t.t.^],$.t^I,...t.$.$^A,..T.\tDDI5?II5?@I5@@@DDD\tIIIIIIIIIIIIIIIIII\t17,24,26,54,95,63,79,9,37,18,75,3,41,95,46,4,49,94",
        "chr1\t3\tg\t22\t^.t.,.,t^+...T$C..tT,ct,aTt$\tD55???5DIII@5@II?5?5@@\tIIIIIIIIIIIIIIIIIIIIII\t60,64,48,97,42,28,92,36,64,58,46,31,58,10,92,97,12,49,13,28,34,63",
        "chr1\t4\tN\t22\t.aC..,$..,.A$.g.Cg*..,*.$\t?DIDIII5DD@@5DI???D5@?\tIIIIIIIIIIIIIIIIIIIIII\t61,64,82,79,35,1,52,89,35,68,17,32,66,68,82,95,100,17,70,13,15,10",
        "chr1\t5\tG\t22\tT^A.TTT.+1c*,..$....,.,,,,.^I*\tI5@55D?@?@@555?@55?DI@\tIIIIIIIIIIIIIIIIIIIIII\t62,75,51,26,66,73,52,99,10,82,44,50,98,95,83,71,82,50,64,54,37,4",
        "chr1\t6\tC\t22\t..A.+2AG.,TATA^]G,G.g.T.A...\tD@@?5D@?@?55@5?I?5@@?5\tIIIIIIIIIIIIIIIIIIIIII\t7,10,97,32,46,59,100,62,35,25,2,97,62,16,57,42,55,56,100,64,29,42",
        "chr1\t7\tN\t22\t*...,,$....,-3acg..a,...T.C*\tDD@?I@@I5D@?I55?D@??D@\tIIIIIIIIIIIIIIIIIIIIII\t68,94,4,95,73,3,3,40,41,32,98,64,6,49,15,82,68,94,8,24,77,81",
        "chr1\t8\tt\t18\tCa,c,...GAG.^I..g,.A\tDDI??II?5@?@5D55DI\tIIIIIIIIIIIIIIIIII\t52,7,100,2,54,17,7,17,62,3,5,40,47,96,49,93,70,86",
        "chr1\t9\tC\t18\t.,.$,^5.,^-,..g.,,.G^+TA,-1T\t@D?5D?D???I??5@?@?\tIIIIIIIIIIIIIIIIII\t73,12,24,13,99,99,80,85,44,66,39,74,73,18,12,73,77,98",
        "chr1\t10\tT\t14\t,..-1T.,g.CA,.A.-1T.\tD?ID@5@DDDI@55\tIIIIIIIIIIIIII\t24,40,76,16,32,93,53,97,56,54,56,76,61,94",
        "chr1\t11\tg\t22\t,..+1c..$.ttttTT*,$,+1c..Tt.T.\t?5I5@@D@??5@?55??55??I\tIIIIIIIIIIIIIIIIIIIIII\t29,13,59,57,89,40,27,61,7,43,91,85,36,57,77,32,5,64,67,77,86,29",
        "chr1\t12\tC\t18\t^-.^-.^I,,.t^-.gA..a^-..g.G,\tI?@?@DI5IIIDI@?DD?\tIIIIIIIIIIIIIIIIII\t92,78,4,80,80,12,59,17,96,39,30,60,28,73,60,45,27,63",
        "chr1\t13\tA\t14\t.,G..^-.,.,..^].,T\t@@@?DI?DI?I?5?\tIIIIIIIIIIIIII\t47,66,14,93,58,86,20,55,34,36,46,18,98,72",
        "chr1\t14\tG\t18\t.,t,.$...A^].,.-1T,..T..\t@D?@I@I5@?DDD?555?\tIIIIIIIIIIIIIIIIII\t12,50,21,55,40,9,39,5,86,99,9,50,3,31,31,80,41,25",
        "chr1\t15\tC\t22\tG,,^.,-3acgG..,.T..,+2AGGT.,,$T.^I..\tI??@5@???5@??D??55?I@?\tIIIIIIIIIIIIIIIIIIIIII\t38,47,9,15,45,48,73,80,49,61,54,7,37,22,51,70,72,20,36,34,86,53",
        "chr1\t16\ta\t22\t.gc.$,$,,^I...$GT^-.,^...^-,.^...+2AG,^].\t5@55??5I@DII?@?D??DDDI\tIIIIIIIIIIIIIIIIIIIIII\t28,25,23,97,9,95,62,4,65,46,13,39,56,69,42,61,35,100,83,65,54,74",
        "chr1\t17\tg\t101\t^],...^5t$.CcTA,^+,-3acgTt..+2AGT,,-1TCT.T...T..,$.......,,,..,T,.T.$TT.$t..T^I.T^AT.ctT..,T.t,.,,+2AG.$T..C.$,..t^5*C^...^At.^...^.T.+1c.$,.*.^5T.^+..\t@DDD?I???55?@55DDD5I@@I55D?DI5ID@@5?@?5DDDD5DI@D55D??5D@@55D5I@?D?I@@5ID@I@II@@DI?@?@55DI@D@?I?5DI??@\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\t76,43,71,15,15,45,63,10,47,54,84,72,85,17,89,26,36,75,87,29,38,50,14,93,86,65,3,84,27,95,95,100,47,53,39,17,100,76,65,80,2,21,39,50,27,65,95,43,21,41,76,47,64,28,83,43,8,79,23,97,46,15,61,87,66,99,88,99,45,33,9,50,65,21,13,95,22,15,86,10,20,79,40,62,30,39,25,74,70,79,18,43,55,88,12,15,5,99,53,34,59",
        "chr1\t18\tC\t18\t.A^.AT,g.....Ag,+2AGT,$*T\t?@I555?555@@D?@5I@\tIIIIIIIIIIIIIIIIII\t28,24,3,32,54,10,49,61,49,27,44,6,48,93,68,11,24,62",
        "chr1\t19\tA\t18\t.$^-C.^+,$...G,-1TtTGG.g,,,\t?D555DI@?D@55@?DD@\tIIIIIIIIIIIIIIIIII\t61,70,4,60,44,33,75,43,60,21,62,85,12,69,75,46,20,26",
        "chr1\t20\tN\t18\tcT.a.c,..C..A,,..,\t??IDD@DD?5@5D5ID@?\tIIIIIIIIIIIIIIIIII\t88,16,85,83,40,91,97,29,64,89,88,4,100,13,32,42,68,53",
        "chr1\t21\tG\t14\t.tt.$..$,,^-A..t^].,\tDI5@5@I?DDD@?@\tIIIIIIIIIIIIII\t61,33,79,99,56,8,57,52,6,94,76,39,33,85",
        "chr1\t22\tC\t18\t...$..t.g...,.,,-1T$,^..T\t5DI?D5D?IID?IDDI5?\tIIIIIIIIIIIIIIIIII\t53,81,52,93,56,70,45,51,7,92,33,4,3,42,38,57,10,49",
    ];

    /// <summary>Read-2 mpileup lines (<c>samtools mpileup -O -s</c>).</summary>
    public static string[] Read2Mpileup() =>
    [
        "chr1\t1\tg\t14\t,AA$t,+2AGC..c.A^],,+2AG.\tDI?@?I@I@5IIID\tIIIIIIIIIIIIII\t85,32,34,28,61,65,57,87,28,90,4,50,23,100",
        "chr1\t2\tg\t18\t.....,...A,.$.T,^AT..\t5@?IDI5I5?@5DD?@5I\tIIIIIIIIIIIIIIIIII\t32,40,13,85,47,29,80,88,51,10,5,69,92,76,87,74,32,67",
        "chr1\t3\tg\t18\t.T.^A.$CT.T..C.^.A.^5c$.T*\t??@5D5?55@II???I?5\tIIIIIIIIIIIIIIIIII\t98,26,34,79,85,31,89,82,8,7,43,2,58,50,98,5,12,76",
        "chr1\t4\tN\t14\t^.,.^.A$T...ag...Cg\tDI55@@?5I?5I5?\tIIIIIIIIIIIIII\t26,49,50,55,91,38,81,72,74,34,56,50,34,49",
        "chr1\t5\tG\t22\t..,.TA.....*,.,T.,*t..$\t@?DD?I5@5I5@I@5I5@DI?D\tIIIIIIIIIIIIIIIIIIIIII\t61,62,35,69,17,94,5,71,83,21,78,86,31,57,57,21,94,51,46,11,98,28",
        "chr1\t6\tC\t14\t,A..,,.A.A.,$.,\t?55I?@?5I?5DII\tIIIIIIIIIIIIII\t21,73,43,5,6,54,59,65,67,44,30,47,78,79",
        "chr1\t7\tN\t18\t,.^-T.A.^Ag^5AT$,*.,,+2AGtcC^.g\t@D??I5DD?@II?5?D5@\tIIIIIIIIIIIIIIIIII\t53,46,37,39,81,46,36,25,59,34,16,84,39,98,67,12,57,14",
        "chr1\t8\tt\t14\t.G$.C....C,,.+2AG..$\t@DDI?D?@@@I???\tIIIIIIIIIIIIII\t83,43,14,75,61,75,12,12,56,73,46,45,8,24",
        "chr1\t9\tC\t14\t.A..^..^+..AA.^5...,\t5@5?@DD5@5I55D\tIIIIIIIIIIIIII\t26,6,39,43,57,66,52,53,53,43,7,62,57,72",
        "chr1\t10\tT\t18\tg,.^.CC,c$^-..,.GC.a..G\tII55?@@II@D5I?5@I@\tIIIIIIIIIIIIIIIIII\t50,75,97,77,97,29,11,10,49,71,66,95,91,94,32,92,98,95",
        "chr1\t11\tg\t14\t.TA$Ac...Ta$,^...$C\t5@5D5D5DI@DDII\tIIIIIIIIIIIIII\t5,73,51,87,98,57,51,89,23,85,10,100,47,63",
        "chr1\t12\tC\t14\t^+,.$,+2AG.A,.GA.$,.TA\tDII5@I@II@5@I5\tIIIIIIIIIIIIII\t91,51,40,44,29,79,37,18,100,66,95,59,27,62",
        "chr1\t13\tA\t22\t.C...c.,.....G^+*.$^-*^-GC,.C\t?DDDI@5DD5@5??I?5?DDD?\tIIIIIIIIIIIIIIIIIIIIII\t8,64,87,43,68,45,97,21,38,21,40,46,30,32,64,38,46,13,16,69,29,71",
        "chr1\t14\tG\t22\t..$.^+,T..+1c$A.T...A^-..A..,$Tc\tDD55I??D?5D5555@55I5?I\tIIIIIIIIIIIIIIIIIIIIII\t93,72,45,83,18,88,64,57,99,87,11,49,73,18,79,79,3,34,27,52,24,38",
        "chr1\t15\tC\t22\t..a..G^+..A.,.$,A..,,.GT.\tI5?@I@?I?@???D5?II5D5I\tIIIIIIIIIIIIIIIIIIIIII\t45,40,31,1,75,13,86,38,72,3,79,1,75,61,75,37,24,44,41,95,87,80",
        "chr1\t16\ta\t14\t..,-1T.G.$G.t.G*^].,+2AG$\t?D55IID@?D@D@5\tIIIIIIIIIIIIII\t22,1,82,79,77,66,45,77,31,64,49,72,16,23",
        "chr1\t17\tg\t101\t^+.tC,^.,.A,..,..C,,$C.$.,TaT.$,AC,^+AT,-3acg,TtA$At..T,C..C,T..c,-3acg..$AT.tA^.,*c.C,a,.^]CA,.Tt.,+2AG$T*A..-1T,,at$,C.^+At,c.+1c..**.,,..\t5I???II?5@ID?@5@DII@@5@D?IDIII55DDD5I@5DI5I5??@5@@D@D5D@5555?55@D5@@@I??@D?DDD?@D@55??5@5D@@ID@?D?5?I\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\t88,83,61,26,76,51,34,33,15,99,80,68,11,1,64,89,29,33,56,71,55,51,48,9,60,67,59,47,68,56,18,99,58,30,69,84,23,85,75,49,9,44,71,46,16,78,96,20,47,46,35,73,10,81,74,42,43,80,48,94,39,89,84,56,14,38,37,51,70,81,63,95,94,4,11,37,67,84,22,6,19,9,15,47,34,50,95,21,74,1,76,99,93,28,71,9,27,4,63,72,87",
        "chr1\t18\tC\t18\t.G.^]A.A.T,A$A...^...,$^Aa\t?I?II?5D?I5?5@DD@D\tIIIIIIIIIIIIIIIIII\t77,98,13,69,2,58,87,22,82,11,10,45,77,8,19,66,51,19",
        "chr1\t19\tA\t14\tG*...C,GC**..$,\t5@?@I??5D?@?D5\tIIIIIIIIIIIIII\t82,82,31,90,72,52,36,55,3,64,100,54,64,93",
        "chr1\t20\tN\t14\tT.CtgCc*G,C..,\tII5@IDI5D@@5I5\tIIIIIIIIIIIIII\t85,74,41,15,21,10,63,9,38,95,13,12,5,4",
        "chr1\t21\tG\t22\tc^IaA.-3acga.Tt^5A..C.C,^+..^].^],..$C\t@?555II?5I@D5I@5?5?@I@\tIIIIIIIIIIIIIIIIIIIIII\t19,70,77,41,83,90,20,2,35,52,58,43,25,29,11,44,34,18,10,1,27,15",
        "chr1\t22\tC\t14\t^.T.^I..AA$,,.-3acgT..A.\t@?I@@D55DDI@D?\tIIIIIIIIIIIIII\t9,81,12,85,99,79,93,34,55,33,26,64,89,91",
    ];
}
