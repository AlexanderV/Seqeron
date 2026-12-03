// RNA-PKPREDICT-001 / RNA-PKRECURSIVE-001 — oracle-locked rows (ViennaRNA-primitive independent oracle).
//
// Each row of `Rows`: sequence, ViennaRNA 2.7.2 MFE (NNDB-precision Turner 2004 parameter file, md.dangles = 2),
//           pknotsRG-over-Turner-2004 optimum of the single-knot space, of the full recursive grammar (relaxed helices,
//           the pknotsRG-mfe default), and the dot-bracket of both optima.
// Each row of `StrictRows`: sequence, single-knot and recursive optimum with strict bulge-free helices (relaxedHelices: false).
// The optima are the energies of an independent Python implementation of the documented grammar
// that takes EVERY nested energy (hairpin / interior / multiloop / exterior stem / stack / helix-end mismatch / 1-nt bulge)
// from ViennaRNA `E_Hairpin`, `E_IntLoop`, `E_MLstem`, `E_ExtLoop` (docs/Evidence/RNA-PKPREDICT-001-Evidence.md §6);
// the helix rules (minimum-energy helix, relaxed 1-nt bulge, getbeta cut-back) were validated against the compiled
// pknotsRG-mfe program (Evidence §6.2). Sequences containing NNDB-only terms ViennaRNA lacks in their plain MFE
// (special C bulge, GGUC stack, special GU closure, all-C loops) are excluded; the 1-nt bulge degeneracy / special-C
// terms of a knot helix are added to the oracle from the NNDB rule.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

internal static class PknotsRgOracleData
{
    // { sequence, viennaMfe, singleKnotOptimum, recursiveOptimum, singleDotBracket, recursiveDotBracket }
    internal static readonly object[][] Rows =
    {
        new object[] { "GGGGAACCCCAACCCCAAGGGG", -7.84, -13.56, -13.56, "((((..[[[[..))))..]]]]", "((((..[[[[..))))..]]]]" },
        new object[] { "GGGCGAAAGCCCAAGGGGAACCCCAACCCCAAGGGG", -15.98, -21.70, -21.70, "((((....))))..((((..[[[[..))))..]]]]", "((((....))))..((((..[[[[..))))..]]]]" },
        new object[] { "GGCGCGGCACCGUCCGCGGAACAAACGG", -7.90, -10.51, -10.51, "..(((((..[[[[)))))......]]]]", "..(((((..[[[[)))))......]]]]" },
        new object[] { "UCAAGUAUUCCGAAGCUCAACGGGAAAAUGAGCUA", -6.54, -12.31, -12.31, ".......(((((.[[[[[[.)))))...]]]]]].", ".......(((((.[[[[[[.)))))...]]]]]]." },
        new object[] { "UCAUGUUAGCUCAUGAAUGGCU", -4.22, -5.93, -5.93, "(((((..[[[[)))))..]]]]", "(((((..[[[[)))))..]]]]" },
        new object[] { "UGCCGUCGUAAGCAAAACGACUCG", -5.14, -7.52, -7.52, "(((.[[[[[..)))..]]]]]...", "(((.[[[[[..)))..]]]]]..." },
        new object[] { "ACCGCAAUGGGUGAAAGCGAUACACCCA", -7.53, -11.31, -11.31, "..(((..[[[[[[...)))...]]]]]]", "..(((..[[[[[[...)))...]]]]]]" },
        new object[] { "UCCCACCCAACGUGUGGGUGUUAUACACGGACC", -8.63, -12.94, -12.94, "...((((((.[[[[)))))).....]]]]....", "...((((((.[[[[)))))).....]]]]...." },
        new object[] { "AGACUAGCUCCGCGAGUCUCGGAGC", -8.27, -8.89, -8.89, "..(((.[[[[[[..)))..]]]]]]", "..(((.[[[[[[..)))..]]]]]]" },
        new object[] { "CGGAGGCCCAAUGCAAGUGGUUUGCCCGAAGCC", -5.69, -6.81, -6.81, "(((.[[[.....((((.....)))))))..]]]", "(((.[[[.....((((.....)))))))..]]]" },
        new object[] { "CGCACCGCGGUGGCGACCGAACGCCGCGAACGG", -12.98, -15.30, -15.30, "(((..[[[[[[[)))......]]]]]]].....", "(((..[[[[[[[)))......]]]]]]]....." },
        new object[] { "ACCCAGGGAUCCGGAAGCCCUGAACUCCGGCGU", -7.46, -14.69, -14.69, "...(((((..[[[[[..)))))...]]]]]...", "...(((((..[[[[[..)))))...]]]]]..." },
        new object[] { "UGCUGCGGCGCGUGCUAUUCGCCGUC", -8.27, -8.88, -8.88, ".((.[[[[[[...))....]]]]]].", ".((.[[[[[[...))....]]]]]]." },
        new object[] { "CAGUCCCGGGGCAUCGGGAUUCUGCAU", -10.27, -11.90, -11.90, "..(((((((.[[[)))))))..]]]..", "..(((((((.[[[)))))))..]]].." },
        new object[] { "CUGGAUGUGUCCCUAAAGCGAG", -0.96, -0.96, -0.96, "..(((....)))..........", "..(((....))).........." },
        new object[] { "CAAGCGCAGAGCUUAAUCUU", -3.38, -3.38, -3.38, ".((((.....))))......", ".((((.....))))......" },
        new object[] { "CUGCACUGCACUCGGAGUGGUU", -5.13, -5.13, -5.13, "...((((.(....).))))...", "...((((.(....).))))..." },
        new object[] { "UUAAAGCCUAACGGAUAGCCG", -1.82, -1.82, -1.82, "...........(((....)))", "...........(((....)))" },
        new object[] { "GCCCACAGACAGUUGGACGUGCAGUGCACC", -5.09, -5.09, -5.09, "..(((........)))..((((...)))).", "..(((........)))..((((...))))." },
        new object[] { "CAACAUUUUCAAUAAUGAUCGAUGG", -2.29, -2.29, -2.29, "...((((.(((....)))..)))).", "...((((.(((....)))..))))." },
        new object[] { "CCCAUCUGGUAGGGAACCCAGUCCGGAACGCUCCGUUGCG", -9.82, -11.36, -14.27, "(((..[[[[..)))...]]]]..((.((((...)))).))", "(((..[[[[..)))...]]]]..((((.[[[))))..]]]" },
        new object[] { "GGCAUCCGAGCCUCCGGAUCGGCCGCAAGCCAAGCG", -10.78, -12.28, -13.90, "(((.[[[[.)))..]]]]..(((.....))).....", "(((.[[[[.)))..]]]]..(((.[[..)))..]]." },
        new object[] { "CUCGUAUGCGACGAGUAACGCAUGCCGGAGCCCACCGGUUGGC", -14.39, -16.36, -17.48, "(((((.[[[[)))))...]]]].(((((......)))))....", "(((((.[[[[)))))...]]]]..((((.[[[..))))..]]]" },
        new object[] { "GCCAGCGGCCUUACGGGAUAGGCAUACCCGGGCAACGC", -10.96, -11.56, -12.15, "(((.[[[......((((.((....)))))))))..]]]", "(((.[[[((((..[[[[..))))...]]]])))..]]]" },
        new object[] { "CGGAGCCCCUACCGAAGGGGGUACCCGAUAAGCUCGGGAAAGCUU", -17.08, -20.10, -22.78, "(((.[[[[[[.)))..]]]]]].(((((.....))))).......", "(((.[[[[[[.)))..]]]]]].(((((.[[[[)))))...]]]]" },
        new object[] { "CGGAAGGGGUACCGAUACCCCAUUCGAGAGAGACUCGAUUCUC", -14.99, -16.12, -17.38, ".....((((((....))))))...((((.[[[[))))..]]]]", ".((..[[[[[[))..]]]]]]...((((.[[[[))))..]]]]" },
        new object[] { "CCGCUUGGAGUGCGGAAACUCCUUUCGGAAGCCGUCCGUACGGC", -17.43, -18.85, -22.38, "((((..[[[[[))))..]]]]]........(((((....)))))", "((((..[[[[[))))..]]]]]...((((.[[[[))))..]]]]" },
        new object[] { "CGCCCGGGCAAGGCGGGAAACCGCCAAGCGGGAGCCCCCCCCCGCCUGGGGGCAAGCCCGGGCG", -43.46, -43.46, -46.66, "(((((((((..(((((....)))))........((((((........))))))..)))))))))", "(((((((((..(((((....)))))..(((((.[[[[[[.)))))..]]]]]]..)))))))))" },
        new object[] { "CGCCGGGGAACCCGGGAAACCGGGAACGGGGCUGCGCCAUCCCCGUAAGGCGCAACCCCGGCG", -36.26, -36.26, -40.47, "((((((((..(((((....))))).((((((.((...)).)))))).........))))))))", "((((((((..(((((....))))).((((((.[[[[[[..))))))..]]]]]].))))))))" },
        new object[] { "UGUGCCUAGCGAGUGGGGCACAAUCACCCUCG", -10.75, -12.80, -12.80, "(((((((..[[[[.[))))))).....]]]]]", "(((((((..[[[[.[))))))).....]]]]]" },
        new object[] { "CCGAGCAACCGUAGGACUCGCCUCCACGGUA", -9.42, -12.91, -12.91, ".((((..[[[[[.[[[))))..]]]]]]]].", ".((((..[[[[[.[[[))))..]]]]]]]]." },
        new object[] { "UGCAACUACAUGCCGAGUGUCAGCAUGA", -5.84, -6.31, -6.31, ".(((.((.[[[[[..)))))..]]]]].", ".(((.((.[[[[[..)))))..]]]]]." },
        new object[] { "CGCCGCGAGCGCGGCGCGGCGCCGACGUAUC", -12.88, -15.36, -15.36, "..(((((.[[[[[[)))))..]]].]]]...", "..(((((.[[[[[[)))))..]]].]]]..." },
        new object[] { "UCAGCAACGCGUUCUGCAUGUCCGCAAC", -3.48, -4.05, -4.05, ".(((((..[[[...))).))..]]]...", ".(((((..[[[...))).))..]]]..." },
        new object[] { "GUGGUUGCGGCUCGGCCCGUGUCGGG", -5.44, -5.84, -5.84, "......(((((.[[)).)))..]]..", "......(((((.[[)).)))..]].." },
        new object[] { "GUUGGUACGCUACCAAGACCCGUGCGUAGUGG", -7.09, -9.24, -9.24, "...(((.[[[[[[[[..)))..]].]]]]]].", "...(((.[[[[[[[[..)))..]].]]]]]]." },
        new object[] { "CGGCGGCCAUUGGGCCGCCGCUCGAGCGGCCU", -17.54, -18.38, -18.38, "(((((((....[[[[[))))).))...]]]]]", "(((((((....[[[[[))))).))...]]]]]" },
        new object[] { "UGCGGAGUAGCCCUGCUCCGGCUUAGGGCGCG", -11.19, -13.48, -13.48, ".((((((((.[[[)))))).))...]]]....", ".((((((((.[[[)))))).))...]]]...." },
        new object[] { "GCCGCGCGGCAGCGCCCGCGGCCGGCGCG", -16.36, -19.48, -19.48, "((((((.(((.[[)))))))))..]]...", "((((((.(((.[[)))))))))..]]..." },
        new object[] { "CAGGGGGCGCCCGGGCUCGCCCGCGGGCCGG", -14.84, -15.74, -15.74, "....(((((.[[[.[[[)))))...]]]]]]", "....(((((.[[[.[[[)))))...]]]]]]" },
        new object[] { "GUGGCCGAGCGGGGGAGCCGGCCACCCACCCC", -17.23, -21.81, -21.81, "(((((((.((.[[[[.)))))))))...]]]]", "(((((((.((.[[[[.)))))))))...]]]]" },
        new object[] { "GCACCGGACAAGCGAGUGUGGACGCUUGCU", -9.53, -10.89, -10.89, "((((.[[.[[[[[[.))))...]]]]]]]]", "((((.[[.[[[[[[.))))...]]]]]]]]" },
        new object[] { "CCGGGCCCCACGGGGGGCGCCGGGCCGGCC", -18.64, -19.60, -19.60, ".((((((((.[[[))))).)))..]]]...", ".((((((((.[[[))))).)))..]]]..." },
        new object[] { "CGGCGGCCCGGCCGCCCCAGCGGCA", -11.42, -12.58, -12.58, ".((((((.[[))))))....]]...", ".((((((.[[))))))....]]..." },
        new object[] { "GAUCCCGCGGCGGGAGUAUCCUG", -6.18, -7.34, -7.34, "..(((((.[[)))))....]]..", "..(((((.[[)))))....]].." },
        new object[] { "CCCAAGCCCGGGGGCUUGGGACCCAAGCCC", -14.82, -17.28, -17.28, ".(((((((.[[[)))))))..]]]......", ".(((((((.[[[)))))))..]]]......" },
        new object[] { "CCGGCCCGGCCGAGCACCCGG", -5.14, -5.80, -5.80, ".((((.[[))))......]].", ".((((.[[))))......]]." },
        new object[] { "ACAUCUCAGGGCUGAGAAAGCAGC", -4.19, -5.41, -5.41, "...(((((..[[)))))..]]...", "...(((((..[[)))))..]]..." },
        new object[] { "GGGUUGCGGCCCGUCGCG", -5.38, -9.86, -9.86, "((((.[[[))))..]]].", "((((.[[[))))..]]]." },
    };

    // { sequence, strictSingleOptimum, strictRecursiveOptimum }  (relaxedHelices: false)
    internal static readonly object[][] StrictRows =
    {
        new object[] { "GGGGAACCCCAACCCCAAGGGG", -13.56, -13.56 },
        new object[] { "GGGCGAAAGCCCAAGGGGAACCCCAACCCCAAGGGG", -21.70, -21.70 },
        new object[] { "GGCGCGGCACCGUCCGCGGAACAAACGG", -10.51, -10.51 },
        new object[] { "UCAAGUAUUCCGAAGCUCAACGGGAAAAUGAGCUA", -12.31, -12.31 },
        new object[] { "UCAUGUUAGCUCAUGAAUGGCU", -5.93, -5.93 },
        new object[] { "UGCCGUCGUAAGCAAAACGACUCG", -7.52, -7.52 },
        new object[] { "ACCGCAAUGGGUGAAAGCGAUACACCCA", -11.31, -11.31 },
        new object[] { "UCCCACCCAACGUGUGGGUGUUAUACACGGACC", -12.94, -12.94 },
        new object[] { "AGACUAGCUCCGCGAGUCUCGGAGC", -8.89, -8.89 },
        new object[] { "CGGAGGCCCAAUGCAAGUGGUUUGCCCGAAGCC", -6.81, -6.81 },
        new object[] { "CGCACCGCGGUGGCGACCGAACGCCGCGAACGG", -15.30, -15.30 },
        new object[] { "ACCCAGGGAUCCGGAAGCCCUGAACUCCGGCGU", -14.69, -14.69 },
        new object[] { "UGCUGCGGCGCGUGCUAUUCGCCGUC", -8.88, -8.88 },
        new object[] { "CAGUCCCGGGGCAUCGGGAUUCUGCAU", -11.90, -11.90 },
        new object[] { "CUGGAUGUGUCCCUAAAGCGAG", -0.96, -0.96 },
        new object[] { "CAAGCGCAGAGCUUAAUCUU", -3.38, -3.38 },
        new object[] { "CUGCACUGCACUCGGAGUGGUU", -5.13, -5.13 },
        new object[] { "UUAAAGCCUAACGGAUAGCCG", -1.82, -1.82 },
        new object[] { "GCCCACAGACAGUUGGACGUGCAGUGCACC", -5.09, -5.09 },
        new object[] { "CAACAUUUUCAAUAAUGAUCGAUGG", -2.29, -2.29 },
        new object[] { "CCCAUCUGGUAGGGAACCCAGUCCGGAACGCUCCGUUGCG", -11.36, -14.27 },
        new object[] { "GGCAUCCGAGCCUCCGGAUCGGCCGCAAGCCAAGCG", -12.28, -13.90 },
        new object[] { "CUCGUAUGCGACGAGUAACGCAUGCCGGAGCCCACCGGUUGGC", -16.36, -17.48 },
        new object[] { "GCCAGCGGCCUUACGGGAUAGGCAUACCCGGGCAACGC", -11.56, -12.15 },
        new object[] { "CGGAGCCCCUACCGAAGGGGGUACCCGAUAAGCUCGGGAAAGCUU", -20.10, -22.78 },
        new object[] { "CGGAAGGGGUACCGAUACCCCAUUCGAGAGAGACUCGAUUCUC", -16.12, -17.38 },
        new object[] { "CCGCUUGGAGUGCGGAAACUCCUUUCGGAAGCCGUCCGUACGGC", -18.85, -22.38 },
        new object[] { "CGCCCGGGCAAGGCGGGAAACCGCCAAGCGGGAGCCCCCCCCCGCCUGGGGGCAAGCCCGGGCG", -43.46, -46.66 },
        new object[] { "CGCCGGGGAACCCGGGAAACCGGGAACGGGGCUGCGCCAUCCCCGUAAGGCGCAACCCCGGCG", -36.26, -40.47 },
        new object[] { "UGUGCCUAGCGAGUGGGGCACAAUCACCCUCG", -12.24, -12.24 },
        new object[] { "CCGAGCAACCGUAGGACUCGCCUCCACGGUA", -9.42, -9.42 },
        new object[] { "UGCAACUACAUGCCGAGUGUCAGCAUGA", -5.84, -5.84 },
        new object[] { "CGCCGCGAGCGCGGCGCGGCGCCGACGUAUC", -14.30, -14.30 },
        new object[] { "UCAGCAACGCGUUCUGCAUGUCCGCAAC", -3.86, -3.86 },
        new object[] { "GUGGUUGCGGCUCGGCCCGUGUCGGG", -5.44, -5.44 },
        new object[] { "GUUGGUACGCUACCAAGACCCGUGCGUAGUGG", -7.22, -7.22 },
        new object[] { "CGGCGGCCAUUGGGCCGCCGCUCGAGCGGCCU", -17.77, -17.77 },
        new object[] { "UGCGGAGUAGCCCUGCUCCGGCUUAGGGCGCG", -13.33, -13.33 },
        new object[] { "GCCGCGCGGCAGCGCCCGCGGCCGGCGCG", -17.06, -17.06 },
        new object[] { "CAGGGGGCGCCCGGGCUCGCCCGCGGGCCGG", -14.84, -14.84 },
        new object[] { "GUGGCCGAGCGGGGGAGCCGGCCACCCACCCC", -18.63, -18.63 },
        new object[] { "GCACCGGACAAGCGAGUGUGGACGCUUGCU", -9.81, -9.81 },
        new object[] { "CCGGGCCCCACGGGGGGCGCCGGGCCGGCC", -18.64, -18.64 },
        new object[] { "CGGCGGCCCGGCCGCCCCAGCGGCA", -12.58, -12.58 },
        new object[] { "GAUCCCGCGGCGGGAGUAUCCUG", -7.34, -7.34 },
        new object[] { "CCCAAGCCCGGGGGCUUGGGACCCAAGCCC", -17.28, -17.28 },
        new object[] { "CCGGCCCGGCCGAGCACCCGG", -5.80, -5.80 },
        new object[] { "ACAUCUCAGGGCUGAGAAAGCAGC", -5.41, -5.41 },
        new object[] { "GGGUUGCGGCCCGUCGCG", -9.86, -9.86 },
    };

    internal static IEnumerable<object[]> RowSource() => Rows;
    internal static IEnumerable<object[]> StrictRowSource() => StrictRows;
}
