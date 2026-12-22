// RNA-ENERGY-001 (R4) - degree-2 loop evaluator by positions: RnaSecondaryStructure.CalculateLoopEnergy.
// Evidence: docs/Evidence/RNA-ENERGY-001-Evidence.md; TestSpec: tests/TestSpecs/RNA-ENERGY-001.md.
// Oracle: ViennaRNA 2.7.2 (Python RNA) fold_compound.eval_int_loop / eval_hp_loop with the NNDB-precision
// parameter file (md.temperature = 37, dangles 2), on 300 random loops (stack, bulges 1-5, interior loops 1x1 ... 7x3,
// hairpins 3-12 nt) over sequences without equal neighbouring bases (ViennaRNA has no bulge-degeneracy term); and the
// public per-loop APIs (CalculateStemEnergy / CalculateBulgeLoopEnergy / CalculateInternalLoopEnergy /
// CalculateHairpinLoopEnergy) on 1500 random loops at 310.15 / 298.15 / 333.15 K.

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_LoopEnergy_Tests
{
    // (sequence, i, j, p, q, ViennaRNA energy in kcal/mol); p = q = -1 is a hairpin loop. 0-based positions.
    private static readonly (string Seq, int I, int J, int P, int Q, double Vienna)[] ViennaLoops =
    {
        ("GUACGAGUACGCUGU", 2, 12, -1, -1, 6.15),
        ("CAUCACAGAUA", 2, 8, 3, 7, -2.35),
        ("GCGCGUGCUGCACAU", 2, 12, 4, 10, -0.4),
        ("CUCAUGCUCUGCA", 2, 10, 5, 9, 3.25),
        ("GCGUCGCUGC", 2, 7, -1, -1, 5.25),
        ("CAUAGAGCAUCGCA", 2, 11, 3, 9, 2.8),
        ("UGUCUGCAGUGACACA", 2, 13, 3, 8, 4.05),
        ("UAUCAUAGAU", 2, 7, -1, -1, 5.35),
        ("UGUCAUGAUGAGCG", 2, 11, 4, 8, 3.7),
        ("CACGAUGCGUAGUG", 2, 11, 5, 10, 3.25),
        ("CAGUACUGUAG", 2, 8, -1, -1, 5.55),
        ("GCACGCGUGUAC", 2, 9, 3, 8, -2.24),
        ("ACUCGCAGAU", 2, 7, -1, -1, 5.35),
        ("UAUGAUAGUCUACA", 2, 11, 4, 8, 3.7),
        ("CUCUAGAUAUAGAG", 2, 11, 4, 9, 1.2),
        ("UGUGUCUGAGU", 2, 8, -1, -1, 4.15),
        ("CACUGAUGAUCGCA", 2, 11, 3, 8, 3.25),
        ("CAGAUCGAGUACUCU", 2, 12, 3, 9, 3.7),
        ("CUCUAUAGCUAGUCGAC", 2, 14, 6, 12, 3.0),
        ("AUGUCACAUGU", 2, 8, 3, 7, -1.36),
        ("GUCUCAGUGAG", 2, 8, -1, -1, 3.6),
        ("GCUCAUCAGA", 2, 7, -1, -1, 5.45),
        ("AGUGCAGAUAGUAUCAUCACA", 2, 18, 8, 12, 3.9),
        ("CAUCGUGAUAUCGCA", 2, 12, 6, 10, 3.7),
        ("AGCGCUGAC", 2, 6, -1, -1, 5.4),
        ("GUAUCACGUGUGU", 2, 10, 4, 9, 1.56),
        ("AGUGAGACAGCAUAUCUACA", 2, 17, 6, 12, 3.3),
        ("CAUCUCUAGUCGCGCA", 2, 13, 8, 12, 4.45),
        ("GCUGCAGACUGCAUA", 2, 12, 3, 8, 3.65),
        ("CGUAUCGCGCUAUC", 2, 11, 6, 10, 4.1),
        ("UCGAUGUAUGCUAG", 2, 11, 4, 9, 1.9),
        ("AGUCUGUAGAU", 2, 8, -1, -1, 5.45),
        ("UGCAGCUACUGUG", 2, 10, -1, -1, 4.5),
        ("GUCUGCGUA", 2, 6, -1, -1, 5.4),
        ("GCUCGACACACU", 2, 9, -1, -1, 5.25),
        ("CGACUCAGUAU", 2, 8, 3, 7, -2.24),
        ("GAGAGUAGUCAG", 2, 9, 4, 8, 2.27),
        ("CGACUGCGCUAC", 2, 9, -1, -1, 5.15),
        ("AGAUCACGAGUCUGU", 2, 12, 3, 9, 3.7),
        ("CUGCUGACACGUCUAUGC", 2, 15, 6, 11, 3.4),
        ("GCUCUGCGUAGAGAG", 2, 12, 3, 7, 4.05),
        ("AUGACGAUAUCGACUA", 2, 13, 5, 10, 1.7),
        ("UCGCUCUCGACUGA", 2, 11, 4, 8, 3.7),
        ("UGAUGAGAUAU", 2, 8, -1, -1, 5.55),
        ("GAGACGUCUGUACGU", 2, 12, 6, 11, 3.65),
        ("GAUGAUCUAUGCA", 2, 10, -1, -1, 5.65),
        ("CUGAUCAUCUCU", 2, 9, 3, 7, 2.53),
        ("UGUCAUCAUAGCG", 2, 10, 5, 9, 3.7),
        ("AGUGAUACUGUC", 2, 9, 3, 8, 0.3),
        ("ACUGAUACG", 2, 6, -1, -1, 5.85),
        ("CUGCAGAUAGCGCGU", 2, 12, 3, 9, 2.8),
        ("UACUACACAUAGAU", 2, 11, 4, 9, 1.2),
        ("GAUCAUAGUAGCUGCU", 2, 13, 4, 8, 5.2),
        ("UGCAGAGUA", 2, 6, -1, -1, 5.4),
        ("ACUGCAGACGUA", 2, 9, 3, 8, -1.41),
        ("CUGAGAGUAUCUC", 2, 10, 3, 7, 3.25),
        ("CAGCGCUCAU", 2, 7, -1, -1, 5.1),
        ("AUCAGAGUGUA", 2, 8, 3, 7, -2.11),
        ("GCUGUACGUAUGUCACUGUC", 2, 17, 5, 10, 6.1),
        ("CUGAUACUCACUACGCUA", 2, 15, -1, -1, 5.4),
        ("GCAUGCUCG", 2, 6, -1, -1, 5.85),
        ("CUACAGCUGU", 2, 7, -1, -1, 5.35),
        ("GCGAUGAUGCUAUGA", 2, 12, 5, 10, 3.7),
        ("GACGAUCACGAUGUGUA", 2, 14, 5, 10, 3.3),
        ("ACUGAUGUAUCAGAGU", 2, 13, 4, 9, 3.7),
        ("AUACGUCUGUGUAC", 2, 11, 5, 10, 3.7),
        ("AUGUGUAUGAUGAGUCAC", 2, 15, 8, 14, 4.45),
        ("ACUCUAUCUAUCGAC", 2, 12, 5, 10, 3.7),
        ("AUCUGUCUGCGCA", 2, 10, 3, 8, 1.69),
        ("ACGCACGAGCUCAU", 2, 11, 6, 10, 3.65),
        ("GCAGUACUACGCGCUGA", 2, 14, 7, 12, 5.2),
        ("ACGAUGUGCGCAC", 2, 10, 4, 9, 1.29),
        ("CAUAGCGUCAGUG", 2, 10, 3, 7, 3.7),
        ("AGCACGACAGUC", 2, 9, -1, -1, 3.9),
        ("GUACGACACACUCA", 2, 11, 4, 8, 3.0),
        ("GCAGCGUAUCUGU", 2, 10, -1, -1, 5.45),
        ("GACUCGUCGACAGUGUA", 2, 14, 3, 9, 4.05),
        ("AUGCAUAUGCGA", 2, 9, 3, 8, -3.42),
        ("ACUACAGUAGUGUACAGU", 2, 15, 6, 12, 4.0),
        ("CAUGAGCGUGCG", 2, 9, 3, 8, 0.3),
        ("UCGCGUGUGCGCGU", 2, 11, 4, 9, 0.5),
        ("GUGCGCGUGUCGCGC", 2, 12, 4, 10, 0.5),
        ("AUCGUGCUGACUAUGUAUGCG", 2, 18, 10, 14, 4.9),
        ("CUCUAGCGCG", 2, 7, -1, -1, 4.2),
        ("CACAGAGCU", 2, 6, -1, -1, 5.4),
        ("UGCGAGUAUCGCA", 2, 10, 4, 8, 1.2),
        ("GAUAUCAGCUACU", 2, 10, 3, 9, -1.33),
        ("GCGUGAUCACGUCAUGC", 2, 14, 5, 11, 2.6),
        ("GCGCGAUCUAUGCUG", 2, 12, 7, 11, 3.6),
        ("UGCUACGUG", 2, 6, -1, -1, 5.4),
        ("AGUACUGAUAGAGUC", 2, 12, 4, 10, 1.6),
        ("CUGAUCAUAC", 2, 7, -1, -1, 5.75),
        ("GUGAGAUGACUCGU", 2, 11, 4, 9, 0.5),
        ("GUGUCAGUCAGUAUCA", 2, 13, 5, 11, 3.7),
        ("GUGUCUAUGUGA", 2, 9, 3, 8, 1.29),
        ("GUGACAGUCGACGUGA", 2, 13, 4, 9, 3.0),
        ("GCAUCUCUGCUCA", 2, 10, 4, 8, 1.2),
        ("CACAGCAGACGUGAU", 2, 12, 5, 10, 2.3),
        ("AGUGCAUGCUGAGAUG", 2, 13, 3, 8, 4.05),
        ("GAGCGCAGUGAGUAG", 2, 12, -1, -1, 6.25),
        ("GUGUGCUGC", 2, 6, -1, -1, 5.85),
        ("GAUCGUAUAGA", 2, 8, -1, -1, 5.65),
        ("UCUACAUGAGCGUC", 2, 11, 4, 9, 1.2),
        ("CACUGCUCAGCGAU", 2, 11, -1, -1, 4.1),
        ("AGUAGCGAGUAGCAGAC", 2, 14, 6, 12, 3.0),
        ("UCUGCGCUGUAUG", 2, 10, 3, 7, 3.7),
        ("UAUGCGUCGCAUAGA", 2, 12, -1, -1, 6.05),
        ("AUCGCGCGUG", 2, 7, -1, -1, 4.1),
        ("GUAUAGAUGUCA", 2, 9, -1, -1, 5.25),
        ("GAGUCUAGACGU", 2, 9, 3, 8, -2.24),
        ("AGCGACACGUAGCGUC", 2, 13, 3, 7, 4.0),
        ("UGCAUCUCGUG", 2, 8, -1, -1, 4.2),
        ("GCUCUCACUAGUAGU", 2, 12, 4, 9, 3.7),
        ("CAUGACAUA", 2, 6, -1, -1, 5.85),
        ("UCAUACAUAUAUCAUAC", 2, 14, -1, -1, 6.45),
        ("CAUAUCAGUGAU", 2, 9, 3, 8, -1.0),
        ("GAUCGAGACGUAUA", 2, 11, 4, 8, 3.0),
        ("CAGUAUGUAUGUGC", 2, 11, 5, 10, 3.7),
        ("AGCGUCGAU", 2, 6, -1, -1, 5.4),
        ("GAGAGUGCUACAGCUA", 2, 13, 6, 10, 2.6),
        ("UAGUGUCUCGAGACUA", 2, 13, 7, 11, 4.5),
        ("ACGAGCAGCAC", 2, 8, -1, -1, 4.4),
        ("GCUAUAUCGCUAUG", 2, 11, 5, 10, 3.7),
        ("CAUGACGCA", 2, 6, -1, -1, 5.85),
        ("GCUAGAGUAUCGCGUG", 2, 13, 3, 7, 4.9),
        ("AUCGCUGUG", 2, 6, -1, -1, 5.4),
        ("GCUCAUCAGCACACAGA", 2, 14, -1, -1, 6.45),
        ("AUGAUGAGUAGAUCGUGCUG", 2, 17, 6, 12, 2.6),
        ("GUGAUCUAGUAGAUCUCA", 2, 15, 6, 12, 4.0),
        ("GAUCAGAGUG", 2, 7, -1, -1, 5.35),
        ("CGCAGUAUCACAGCG", 2, 12, 5, 11, 3.25),
        ("ACACGACGACAUAUAC", 2, 13, 5, 11, 2.6),
        ("ACGCUACUCGAUAU", 2, 11, 4, 9, 1.9),
        ("UCACAUACAGUCAUGC", 2, 13, -1, -1, 6.35),
        ("AUGAGCGCUGCACAC", 2, 12, 4, 8, 3.0),
        ("GACUAGUAGCG", 2, 8, 3, 7, -2.08),
        ("AUCACUGAGCAGUAGAG", 2, 14, 5, 10, 3.3),
        ("GUAGAUGAUACGUCA", 2, 12, 6, 10, 3.0),
        ("CUCGUAGAG", 2, 6, -1, -1, 5.4),
        ("CGAUCGUGCAUCAUCU", 2, 13, -1, -1, 6.35),
        ("GAUGACGUGUACGCUGUC", 2, 15, 3, 9, 4.9),
        ("UCAGUGCGCUCAUCG", 2, 12, -1, -1, 5.15),
        ("CAGUGACAUCAC", 2, 9, 4, 8, 2.27),
        ("AGUGACUCUGAGAGC", 2, 12, 5, 9, 0.6),
        ("UCGCUCUGUCACAC", 2, 11, 3, 7, 3.2),
        ("UCAGAGUCAGUCUGC", 2, 12, -1, -1, 5.85),
        ("ACGAUGCGUGACGU", 2, 11, 4, 9, 1.9),
        ("CACGUCACUCAGUC", 2, 11, 4, 10, 1.72),
        ("UCGACAUGACGUCU", 2, 11, 4, 10, 1.29),
        ("UAUCGUGAU", 2, 6, -1, -1, 5.85),
        ("GAGUAUGCGAGUAC", 2, 11, 3, 8, 3.7),
        ("UAGCAUGUCGCUA", 2, 10, 5, 9, 3.25),
        ("AUAGCGUCACACUAC", 2, 12, 3, 7, 4.05),
        ("UGCUCACAGCG", 2, 8, 3, 7, -2.08),
        ("CUGCUCAGCUC", 2, 8, 3, 7, -3.42),
        ("CGCGUCUCUGUAGCG", 2, 12, 5, 9, 0.9),
        ("AGAUAUGACUCG", 2, 9, 3, 7, 2.7),
        ("CAGCACGCACUCUCGAUCUG", 2, 17, 6, 12, 3.4),
        ("GAUCUCUACGCGUC", 2, 11, 4, 9, 1.9),
        ("CAGCUCUACACAGUGUCU", 2, 15, 8, 14, 4.45),
        ("GUCUAGUGCA", 2, 7, -1, -1, 3.5),
        ("CUGUCACAUGCAG", 2, 10, 3, 9, -2.51),
        ("ACGCUCUCUCGCAGCGA", 2, 14, 6, 12, 3.0),
        ("GCUCGCACGCAGC", 2, 10, 4, 9, 1.69),
        ("AGUGUACAUGAUAUA", 2, 12, 4, 9, 3.7),
        ("AGUAUGCUGAGA", 2, 9, 4, 8, 2.53),
        ("UGAGACGAUGCGACAUGC", 2, 15, 5, 11, 2.1),
        ("AGAGUGUCUGCUAG", 2, 11, 4, 9, 1.9),
        ("CAUAGCACUAUA", 2, 9, -1, -1, 5.05),
        ("CUAGCUCUGU", 2, 7, -1, -1, 5.05),
        ("GUCGACGUC", 2, 6, -1, -1, 5.4),
        ("UGUGUAUACACA", 2, 9, -1, -1, 5.05),
        ("GCGAUACUGAGCUG", 2, 11, 3, 7, 3.65),
        ("UCGAGCAGUACUACAC", 2, 13, 4, 10, 2.3),
        ("GUGAUGAUAUCU", 2, 9, -1, -1, 5.55),
        ("CAGACUCGCAGACGU", 2, 12, 5, 10, 3.0),
        ("AGCAUCAUAGCA", 2, 9, 4, 8, 1.72),
        ("AGCUGCACUAGUACGUA", 2, 14, 5, 10, 2.6),
        ("CGCAUCACUCAUCAGAGAG", 2, 16, 6, 11, 3.4),
        ("GACAGACUCUCGCGCU", 2, 13, 4, 8, 3.8),
        ("CUAUCGAUCACGUAC", 2, 12, 7, 11, 4.5),
        ("GAGUACGUGC", 2, 7, -1, -1, 5.45),
        ("CGUGAUAUCUCGUG", 2, 11, 4, 9, 1.9),
        ("AGUGAGUGUAUGUGAC", 2, 13, 5, 10, 1.4),
        ("GAGUCAGAUAU", 2, 8, 3, 7, -1.36),
        ("UAGUACAGUAUACUA", 2, 12, 6, 10, 3.0),
        ("CUAGACUGUGCUGU", 2, 11, 5, 9, 3.0),
        ("GUGCAUCGU", 2, 6, -1, -1, 5.4),
        ("UCGUGACUG", 2, 6, -1, -1, 5.4),
        ("GCUCUCUACGUCUAUC", 2, 13, 7, 12, 4.5),
        ("UGUCUCGUGUAGA", 2, 10, 3, 8, 1.45),
        ("UAGUCGCGA", 2, 6, -1, -1, 5.4),
        ("ACGACUACUGACAGCGA", 2, 14, -1, -1, 5.3),
        ("GUGCAUCGCGC", 2, 8, 3, 7, -3.42),
        ("GCGAGCUGUGCGAUAU", 2, 13, 3, 8, 4.5),
        ("UGAUAGUGCGCUCUCG", 2, 13, 7, 12, 4.05),
        ("AUGUGAUGAUCUCGA", 2, 12, 5, 11, 3.25),
        ("UAGUCACACGUGUAC", 2, 12, 5, 10, 3.7),
        ("UGACGACGCUCA", 2, 9, 3, 7, 1.56),
        ("AUAUGAGUCU", 2, 7, -1, -1, 5.45),
        ("GCGAGAGUGAUCUGC", 2, 12, 4, 10, 1.9),
        ("GUACAGUCUCGUAU", 2, 11, 6, 10, 4.1),
        ("GAUAGUAUCAGA", 2, 9, 3, 7, 2.47),
        ("UAUGCAGUCGUACGAC", 2, 13, -1, -1, 6.15),
        ("GCGCUAGUAUAGCAG", 2, 12, 4, 8, 3.0),
        ("AUCGAGUCGCGAC", 2, 10, -1, -1, 4.5),
        ("UCAUCAGUCU", 2, 7, -1, -1, 5.45),
        ("UAUCUGAUCGACG", 2, 10, 4, 9, 2.53),
        ("GAGAUGAGCGCUCUCUAU", 2, 15, 7, 13, 5.2),
        ("GCUGCAUAUGCAUCGCU", 2, 14, 7, 12, 5.2),
        ("GCUAUGAUGUG", 2, 8, -1, -1, 5.35),
        ("CACGAGAGUGUGCA", 2, 11, 4, 10, 1.69),
        ("AGAUAUGCAGUGC", 2, 10, -1, -1, 5.85),
        ("CAUCGAGCU", 2, 6, -1, -1, 5.85),
        ("AGCUGAGUGAG", 2, 8, -1, -1, 3.6),
        ("UGAUCGACUGUGAUAU", 2, 13, 3, 9, 4.1),
        ("AGACUGCUGCACUGUAG", 2, 14, 3, 8, 4.45),
        ("GCGCAGUGCUAUAU", 2, 11, -1, -1, 5.35),
        ("UCUACGUCACU", 2, 8, -1, -1, 5.35),
        ("CAGCGUAUAUGCUAG", 2, 12, 4, 9, 3.7),
        ("CAGCAGUAGACUCAC", 2, 12, 3, 8, 3.2),
        ("CAGAGCUCUAGAUCAUAU", 2, 15, 8, 14, 4.9),
        ("UGUCUCGACGCUGCA", 2, 12, 5, 9, 1.9),
        ("CUCUCUCACGUGCGUG", 2, 13, 6, 11, 2.3),
        ("AUGUGUAGUGA", 2, 8, -1, -1, 5.55),
        ("CGUAGCGAUACU", 2, 9, 4, 8, 2.8),
        ("CACGAUCUAGUAGUA", 2, 12, 7, 11, 4.05),
        ("AUGCACGCGAUGCGU", 2, 12, 7, 11, 3.6),
        ("GCGACUACAUCGA", 2, 10, 3, 9, -2.35),
        ("UAGAUACGAGUCU", 2, 10, 4, 8, 1.9),
        ("ACAGAUGUGAUCAGCUAC", 2, 15, 6, 10, 4.1),
        ("GCUGUAUCUAGUC", 2, 10, 3, 7, 3.25),
        ("UAUCAUAGUCACGCG", 2, 12, 5, 10, 3.7),
        ("ACAGUCUCUGCGUGC", 2, 12, 5, 9, 0.2),
        ("UCGCGUCAGCGUCUC", 2, 12, 3, 8, 3.2),
        ("UCGAUGCGCUC", 2, 8, -1, -1, 4.4),
        ("GCUAUAGUCAUG", 2, 9, 3, 7, 2.47),
        ("CGUCACGUAUAGACG", 2, 12, 4, 9, 3.7),
        ("GUCUAGCAGACGAUGUG", 2, 14, 3, 9, 4.05),
        ("ACGUGUGUAUGUACGA", 2, 13, 4, 9, 3.0),
        ("UGUCGACGCUGACA", 2, 11, 3, 7, 3.65),
        ("GAGUGCGCUGA", 2, 8, -1, -1, 5.35),
        ("ACUGUCGUACAGC", 2, 10, 3, 9, -2.11),
        ("ACUACAGUG", 2, 6, -1, -1, 5.85),
        ("CUGACGCUGCUA", 2, 9, 3, 7, 1.45),
        ("GAUGCACACUAGAU", 2, 11, 3, 8, 3.25),
        ("AGCAUACUCGCGAC", 2, 11, 4, 9, 0.5),
        ("AUAUGCUGC", 2, 6, -1, -1, 5.85),
        ("UCGCUCUGUGC", 2, 8, 3, 7, -2.51),
        ("GCUGCGCAGUGUAUG", 2, 12, 3, 9, 3.7),
        ("ACGAGCGCUCUC", 2, 9, 4, 8, 2.27),
        ("AUGAGAGCAUGCAUGU", 2, 13, 4, 9, 3.7),
        ("UGUAUGAUCACGAU", 2, 11, 4, 9, 1.9),
        ("AGAUGUCUGACGCAUGC", 2, 14, 4, 10, 3.0),
        ("CAUCAUACAUAGAGC", 2, 12, -1, -1, 6.15),
        ("GAGUCUCUGACUGU", 2, 11, -1, -1, 5.15),
        ("UGCUAUCUCUGCU", 2, 10, -1, -1, 3.9),
        ("CAUCUAUGAGACA", 2, 10, 4, 8, 1.9),
        ("UGCAUCAGUAUAGUC", 2, 12, 6, 10, 3.0),
        ("AUCGCUAUAUCGUGCG", 2, 13, 5, 11, 3.0),
        ("CUGCGAGUAUACUGUGC", 2, 14, 6, 11, 3.3),
        ("CGCGUGAGAGUG", 2, 9, -1, -1, 3.1),
        ("AGUGCACUAUA", 2, 8, 3, 7, -1.0),
        ("CGUGCUCUGCAUAUGAUA", 2, 15, -1, -1, 5.15),
        ("AGACUGAUACUCU", 2, 10, 5, 9, 3.25),
        ("ACUGCUACUCGAGCA", 2, 12, 3, 9, 3.25),
        ("GCUCGUGCU", 2, 6, -1, -1, 5.85),
        ("CGCGCUAUCGCGUA", 2, 11, 5, 9, 3.0),
        ("AUACGCAUGC", 2, 7, -1, -1, 5.45),
        ("ACUCUCAGACACGUG", 2, 12, 4, 8, 3.7),
        ("AUGUAUACGC", 2, 7, -1, -1, 4.5),
        ("AUAUGUGCAGUCA", 2, 10, 3, 8, 2.7),
        ("CGCUCGUGUAGAGCG", 2, 12, 3, 7, 4.05),
        ("CGUGAGCAUGUAUAUC", 2, 13, 4, 10, 2.6),
        ("CAUCUAGUAUCUGUGCU", 2, 14, 6, 10, 2.7),
        ("AGUCUCGACAGC", 2, 9, -1, -1, 5.25),
        ("CAGUGACUA", 2, 6, -1, -1, 5.4),
        ("UAGCUGCGUGU", 2, 8, -1, -1, 5.55),
        ("CUGUGUAGAUGCAUCA", 2, 13, 5, 10, 3.4),
        ("GAUGAUAUCGAGUGUG", 2, 13, 5, 9, 4.0),
        ("UGACAGAGUGU", 2, 8, -1, -1, 5.55),
        ("AUAGAUGACGCAUCA", 2, 12, 5, 11, 3.7),
        ("GUGUGACACGCAGUCA", 2, 13, 4, 8, 4.5),
        ("AUAUACUCUGACUCUGU", 2, 14, 5, 9, 3.9),
        ("CAUCGAUGAGAUC", 2, 10, 3, 9, -2.35),
        ("UGAUAUAUCUCAUAU", 2, 12, 4, 9, 3.7),
        ("GAUAUCGCUGUGACA", 2, 12, 4, 9, 2.6),
        ("AGAGUGUACAGUAG", 2, 11, 4, 10, 2.44),
        ("GAGAUCGUAGUGU", 2, 10, 5, 9, 3.25),
        ("UCGCUGUAGAUCUCA", 2, 12, 5, 10, 3.7),
        ("ACGUGUCUGUGCGAUCAG", 2, 15, 8, 14, 4.45),
        ("GUGCUGCGUCUCAU", 2, 11, 3, 7, 3.2),
        ("GCUGAGAGUA", 2, 7, -1, -1, 4.65),
        ("ACUAUGAUAGCUGAG", 2, 12, 5, 11, 3.7),
        ("GUGAGUGAGCGCUG", 2, 11, 5, 10, 3.25),
        ("CUAUAUCUAUGU", 2, 9, 3, 8, -1.1),
        ("GCGAUAUGUAGUAGCAC", 2, 14, 5, 11, 0.7),
        ("CUAGUCUGA", 2, 6, -1, -1, 5.85),
        ("CUGUCUCAGCGUAC", 2, 11, -1, -1, 5.35),
        ("CUAUACGUGA", 2, 7, -1, -1, 5.45),
    };

    [Test]
    public void CalculateLoopEnergy_Matches_ViennaRnaOnRandomLoops()
    {
        Assert.That(ViennaLoops, Has.Length.EqualTo(300));
        var bad = new List<string>();
        foreach (var (seq, i, j, p, q, expected) in ViennaLoops)
        {
            double actual = CalculateLoopEnergy(seq, i, j, p, q);
            if (Math.Abs(actual - expected) > 1e-9)
                bad.Add($"{seq} ({i},{j},{p},{q}) ours {actual} Vienna {expected}");
        }
        Assert.That(bad, Is.Empty, string.Join("\n", bad.Take(10)));
    }

    [Test]
    public void CalculateLoopEnergy_LowercaseAndDna_SameAsRna()
    {
        Assert.Multiple(() =>
        {
            foreach (var (seq, i, j, p, q, _) in ViennaLoops.Take(60))
            {
                double rna = CalculateLoopEnergy(seq, i, j, p, q);
                Assert.That(CalculateLoopEnergy(seq.ToLowerInvariant(), i, j, p, q), Is.EqualTo(rna), seq);
                Assert.That(CalculateLoopEnergy(seq.Replace('U', 'T'), i, j, p, q), Is.EqualTo(rna), seq);
            }
        });
    }

    [TestCase(310.15)]
    [TestCase(298.15)]
    [TestCase(333.15)]
    public void CalculateLoopEnergy_EqualsPerLoopApis_OnRandomLoops(double temperature)
    {
        var rng = new Random(20261215 + (int)temperature);
        var pairs = new[] { "AU", "UA", "GC", "CG", "GU", "UG" };
        string Rand(int n)
        {
            var c = new char[n];
            for (int k = 0; k < n; k++)
            {
                c[k] = "ACGU"[rng.Next(4)];
            }
            return new string(c);
        }
        var model = TurnerModel.ForTemperature(temperature);
        var counts = new Dictionary<string, int>();
        var bad = new List<string>();

        for (int c = 0; c < 500; c++)
        {
            string cp = pairs[rng.Next(6)], ip = pairs[rng.Next(6)];
            int kind = rng.Next(5);
            double expected, actual;
            string seq; int i, j, p, q;
            string label;
            if (kind == 0) // hairpin
            {
                int h = rng.Next(3, 14);
                seq = Rand(2) + cp[0] + Rand(h) + cp[1] + Rand(2);
                i = 2; j = i + h + 1; p = q = -1;
                bool special = seq[(i - 2)..i] == "GG" && cp == "GU";
                string loop = seq.Substring(i + 1, h);
                double loopE = CalculateHairpinLoopEnergy(loop, cp[0], cp[1], special, temperature);
                var codes = TurnerModel.Encode(seq.Substring(i, h + 2));
                model.HairpinLoop(codes, special, out bool isSpecial);
                bool au = cp is "AU" or "UA" or "GU" or "UG";
                expected = loopE + (au && !isSpecial ? model.TerminalAu : 0.0);
                label = "hairpin";
            }
            else
            {
                int n1 = kind == 1 ? 0 : rng.Next(kind == 2 ? 1 : 0, 7);
                int n2 = kind == 2 ? 0 : rng.Next(kind == 1 ? 1 : 0, 7);
                if (kind == 1 && n2 == 0) n2 = 1;
                if (kind == 2 && n1 == 0) n1 = 1;
                if (kind == 3) { n1 = 0; n2 = 0; } // stack
                seq = Rand(2) + cp[0] + Rand(n1) + ip[0] + Rand(rng.Next(3, 6)) + ip[1] + Rand(n2) + cp[1] + Rand(2);
                i = 2; p = i + n1 + 1; j = seq.Length - 3; q = j - n2 - 1;
                if (n1 == 0 && n2 == 0)
                {
                    var pair = new[]
                    {
                        new BasePair(i, j, cp[0], cp[1], BasePairType.WatsonCrick),
                        new BasePair(p, q, ip[0], ip[1], BasePairType.WatsonCrick),
                    };
                    bool au1 = cp is "AU" or "UA" or "GU" or "UG", au2 = ip is "AU" or "UA" or "GU" or "UG";
                    expected = CalculateStemEnergy(seq, pair, temperature) - ((au1 ? 1 : 0) + (au2 ? 1 : 0)) * model.TerminalAu;
                    label = "stack";
                }
                else if (n1 == 0 || n2 == 0)
                {
                    int size = n1 + n2;
                    bool on5 = n1 > 0;
                    char bulged = on5 ? seq[i + 1] : seq[j - 1];
                    int states = 1;
                    if (size == 1)
                        states += on5 ? (seq[i] == bulged ? 1 : 0) + (seq[p] == bulged ? 1 : 0)
                                      : (seq[j] == bulged ? 1 : 0) + (seq[q] == bulged ? 1 : 0);
                    expected = CalculateBulgeLoopEnergy(size, bulged, seq[i], seq[j], seq[p], seq[q], states, on5, temperature);
                    label = "bulge";
                }
                else
                {
                    expected = CalculateInternalLoopEnergy(n1, n2, seq[i], seq[j], seq[p], seq[q],
                        seq[i + 1], seq[j - 1], seq[p - 1], seq[q + 1], temperature);
                    label = "interior";
                }
            }
            actual = CalculateLoopEnergy(seq, i, j, p, q, temperature);
            counts[label] = counts.GetValueOrDefault(label) + 1;
            if (Math.Abs(actual - expected) > 1e-9)
                bad.Add($"{label} {seq} ({i},{j},{p},{q}) T={temperature}: loop {actual} per-loop APIs {expected}");
        }

        Assert.That(bad, Is.Empty, string.Join("\n", bad.Take(10)));
        Assert.That(counts.Keys, Is.SupersetOf(new[] { "hairpin", "stack", "bulge", "interior" }));
    }

    [Test]
    public void CalculateLoopEnergy_Hairpin_DefaultTemperatureIs37C()
    {
        Assert.That(CalculateLoopEnergy("GGGAAACCC", 2, 6), Is.EqualTo(CalculateLoopEnergy("GGGAAACCC", 2, 6, temperature: 310.15)));
    }

    [Test]
    public void CalculateLoopEnergy_InvalidArguments_Throw()
    {
        const string seq = "GGGGAAAACCCC";
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => CalculateLoopEnergy(null!, 0, 5));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, -1, 5));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 5, 5));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 12));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 11, 1, -1));  // only one of p/q
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 11, 5, 4));   // p >= q
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 11, 0, 5));   // p <= i
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 11, 1, 11));  // q >= j
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateLoopEnergy(seq, 0, 11, temperature: 0));
            Assert.Throws<ArgumentException>(() => CalculateLoopEnergy(seq, 0, 3));                    // G.G closing
            Assert.Throws<ArgumentException>(() => CalculateLoopEnergy(seq, 0, 11, 1, 5));             // G.A inner
        });
    }

    [Test]
    public void CalculateLoopEnergy_HairpinShorterThanThree_ReturnsSentinel()
    {
        Assert.That(CalculateLoopEnergy("GAAC", 0, 3), Is.EqualTo(100.0));
    }

    // LoopEvaluator (prepared sequence): bit-identical to CalculateLoopEnergy for every valid loop, same exceptions.
    [TestCase(310.15)]
    [TestCase(298.15)]
    public void LoopEvaluator_EqualsCalculateLoopEnergy_OnEveryLoopOfRandomSequences(double temperature)
    {
        var rng = new Random(20261221);
        for (int t = 0; t < 40; t++)
        {
            var c = new char[rng.Next(12, 40)];
            for (int k = 0; k < c.Length; k++) c[k] = "ACGUacgutT"[rng.Next(rng.Next(3) == 0 ? 10 : 4)];
            string seq = new(c);
            var ev = new LoopEvaluator(seq, temperature);
            Assert.That(ev.Length, Is.EqualTo(seq.Length));
            for (int i = 0; i < seq.Length; i++)
                for (int j = i + 1; j < seq.Length; j++)
                {
                    if (!CanPair(seq[i], seq[j])) continue;
                    Assert.That(BitConverter.DoubleToInt64Bits(ev.Energy(i, j)),
                        Is.EqualTo(BitConverter.DoubleToInt64Bits(CalculateLoopEnergy(seq, i, j, temperature: temperature))), seq);
                    for (int p = i + 1; p < j; p++)
                        for (int q = p + 1; q < j; q++)
                        {
                            if (!CanPair(seq[p], seq[q])) continue;
                            Assert.That(BitConverter.DoubleToInt64Bits(ev.Energy(i, j, p, q)),
                                Is.EqualTo(BitConverter.DoubleToInt64Bits(CalculateLoopEnergy(seq, i, j, p, q, temperature))), $"{seq} {i},{j},{p},{q}");
                        }
                }
        }
    }

    [Test]
    public void LoopEvaluator_InvalidArguments_ThrowLikeCalculateLoopEnergy()
    {
        const string seq = "GGGGAAAACCCC";
        var ev = new LoopEvaluator(seq);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => _ = new LoopEvaluator(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => _ = new LoopEvaluator(seq, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ev.Energy(-1, 5));
            Assert.Throws<ArgumentOutOfRangeException>(() => ev.Energy(0, 12));
            Assert.Throws<ArgumentOutOfRangeException>(() => ev.Energy(0, 11, 1, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => ev.Energy(0, 11, 0, 5));
            var e1 = Assert.Throws<ArgumentException>(() => ev.Energy(0, 3));
            var e2 = Assert.Throws<ArgumentException>(() => ev.Energy(0, 11, 1, 5));
            Assert.That(e1!.ParamName, Is.EqualTo("rnaSequence"));
            Assert.That(e2!.ParamName, Is.EqualTo("rnaSequence"));
        });
    }
}
