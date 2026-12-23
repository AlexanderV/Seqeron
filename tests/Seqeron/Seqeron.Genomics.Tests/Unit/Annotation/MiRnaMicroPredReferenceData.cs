namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// Excerpt (a few dozen rows, facts only) of the per-hairpin outputs of the microPred feature pipeline shipped with the
/// SMIRP / HuntMi repository (progs/HuntMi/results/&lt;set&gt;/&lt;set&gt;.fasta.fold = RNAfold 1.x structure and MFE,
/// &lt;set&gt;.fasta.all_features = package features; column 6 = dF, column 10 = dS, column 11 = dS/L). The authors' model and
/// range file are bundled as numbers (<c>MiRnaAnalyzer.MicroPredModel.cs</c>, docs/THIRD_PARTY_DATA.md); the full tables are NOT bundled. All 1973 dF values of the four shipped sets (691 + 500 + 282 + 500) were
/// reproduced by <c>CalculateMicroPredFiedlerValue</c> (max |difference| 5e-7, the files print six decimals); the rows here
/// cover every lone-pair class the rule distinguishes.
/// </summary>
internal static class MiRnaMicroPredReferenceData
{
    /// <summary>(class of the row, RNAfold dot-bracket, package dF).</summary>
    public static readonly (string Class, string Structure, double Df)[] DfRows =
    {
        ("lone pair between loops 0x1 and 0x1", "((((..(((((((((..(((.((((.(((((....))).).).)))).)))..)))))))))..)))).", 0.381966),
        ("lone pair between loops 0x1 and 0x1", ".(((((((((...(((((((((..(((.(((....)))...)))...))))..))))).....))))).).))).", 0.198062),
        ("lone pair between loops 0x1 and 0x1", "((((......((((.((((((.(.(((((.(((((((((....)).).))))))))))).).)))))).))))....))))", 0.585786),
        ("lone pair between loops 0x1 and 1x0", ".(((.((((.(((((((((((.(((((....))))).).))))))))..))..))))).)).", 0.585786),
        ("lone pair between loops 0x1 and 1x0", ".(((((((.(((((.((((((((.(((..((((((((............))))))))..))).))))))))).)))).))).)))).", 1.000000),
        ("lone pair between loops 0x1 and 1x0", ".......(((((.(((((((.((((((((.(((..((((((((............))))))))..))).))))))))).)))))).)))))..........", 1.000000),
        ("lone pair between loops 0x1 and 1x1", ".(((((((((.((((.((((((((......))))..)))).).))).))))))))).", 1.000000),
        ("lone pair between loops 0x1 and 1x1", ".(((((((..((((.((((((((.......)))))))).).)))......))))))).", 1.000000),
        ("lone pair between loops 0x1 and 1x1", ".(((((((.(((...((((((((........)).)))))).....))).).))).))).", 1.000000),
        ("lone pair between loops 1x0 and 1x0", ".((.((((((....((.(.(((.((.((.((....)).)).))))))))..)))).)).)).", 0.585786),
        ("lone pair between loops 1x0 and 1x0", ".((((((.(((((((((..(((.(.((((....))))))))....))))))).....)))))))).", 0.381966),
        ("lone pair between loops 1x0 and 1x0", ".((((((((((((((.((.((((.(((.(.(((.........))))))).)))).)).))))))))).)))))", 1.000000),
        ("lone pair between loops 1x0 and 1x1", ".((((.......(....)(((...(((((.(.((......)).))))))...))).....)))).", 0.381966),
        ("lone pair between loops 1x0 and 1x1", ".(((((.(.((((.(((..(((((((((....)).......))))))).))).)))).)))))).", 0.381966),
        ("lone pair between loops 1x0 and 1x1", ".((((((.(((..((((((((.(.((.((((....)))).)).))))))....)))...))))))))).", 0.381966),
        ("lone pair between loops 1x1 and 0x1", ".(((.((((((.((....((((((((.......))))).)))))))))).).))).", 1.000000),
        ("lone pair between loops 1x1 and 0x1", ".((((..(((((.(((((((((((..((...))..)))))))))).).)).))))))).", 0.585786),
        ("lone pair between loops 1x1 and 0x1", "((((((.(((((((((((..(((((((..(((....))))))))))..)))))))))).).)))))).", 0.585786),
        ("lone pair between loops 1x1 and 1x0", ".(((.(((((..(((((.(.((.((((....)))).))).)))))...)))))))).", 1.000000),
        ("lone pair between loops 1x1 and 1x0", ".((((((.(.((.((..(.((((((((......))).))))))..)).))).)))))).", 1.000000),
        ("lone pair between loops 1x1 and 1x0", "((.(.((((.((((((((((((((((.(((......)))....)))))))))))))))).))))).))", 1.000000),
        ("lone pair between loops 1x1 and 1x1", "..(((((.(.(((.((((((((((((......)))...))))))).)).))).).))))).", 1.000000),
        ("lone pair between loops 1x1 and 1x1", ".(((((.....((((.(.((((..((...((((....))))...))..)))).).)))).))))).", 0.381966),
        ("lone pair between loops 1x1 and 1x1", ".(((.((..((((.(.((((..(((.(((......))).....)))..)))).).))))..))....))).", 0.267949),
        ("outer lone pair at position 0", "(..((.(((.((((.(((((.((((((.........))))))))))).)))).))).))..)", 1.000000),
        ("outer lone pair at position 0", "(..(((.(((.(((((.(((((((.(........).)))))))))))).))).)))..)...", 1.000000),
        ("outer lone pair at position 0", "(..((((((..(((((.((.(((((((...........)))))))..)).)))))..))))))..).", 0.381966),
        ("stem of lone pairs only", ".((((((.(((.((((((.((((.(.(....).)..))))))))..)).))).)))))).", 1.000000),
        ("stem of lone pairs only", ".(((.(((((...((((((((..(((((...(((..(.(..((((((((...(((......)))...)))...)))))..))..)))..)))))....)))).)))).))))).))).", 0.152241),
        ("plain random", "(..((((((.((((((((((.(((((((((((((.(((.((....))..))).))))))))))))).)))))))))).))))))..)", 0.585786),
        ("plain random", ".((((...(((..((.((..(((((((.((....)))))))))..)).))..))))))).", 0.381966),
        ("plain random", ".((((.((.(((((((.((.(((.(((...((((.(((....)))..))))...)))....))))).))))))).))...)))).", 0.267949),
        ("plain random", "((((((((.((((..((((((.(((((.........))))).))))))..)))).))))))))", 1.000000),
        ("plain random", "(..(((((((((.(((((((..((((((((.............))))))))..))))))).)))))))))..)", 0.585786),
        ("plain random", ".((.(((((..((..((((((.((.((........)).))))))))))...))))).)).", 0.585786),
        ("plain random", "(((.(((((((.(((((((((((((((.((((((..............)))))))).))))))))))..))).))))))).)))..", 1.000000),
        ("plain random", ".((.((((....((((((((...((((.(....).)))).))))).))))))))).", 0.585786),
    };

    /// <summary>(RNA sequence, RNAfold structure, package dS in cal/(mol·K) rounded to 0.1 by melt.pl).</summary>
    public static readonly (string Sequence, string Structure, double Ds)[] DsRows =
    {
        ("AUCCAGGCUGAAGACGAGGCCGAUUAUUACUGUGUGUGUUGGCACAACACUGACAGGUCGUUCGUCUUUGGAGGUGGAA", ".((((..(..((((((((..((((.....((((..((((((...))))))..))))))))))))))))..)...)))).", -740.9),
        ("CCUGCAGGCAGAAGUGGGGCUGACAGGGCAGAGGGUUGCGCCCCCUCACCAUCCCUUCUGCCUGCAG", ".(((((((((((((.(((..(((..((((..........))))..)))...))))))))))))))))", -643.9),
        ("GUCCCAGCUAGGGUAGACCUAUUGAAUCAGUGUGUUAAGUGUUUACUCGCCAUUCAACAGCUGAUUCAUUGGAUCUACUCUGGUUGGUUU", "...((((((((((((((.(((.(((((((((.((((.((((.........)))).))))))))))))).))).))))))))))))))...", -743.8),
        ("GCGGUGGAGUAGCAUCUCACUCUAAGGUUGAAAUAAAAGUAUUAGAUGAGAAUGACAAUGCCCCGG", ".(((.((.....(((((((.(((((..((........))..))))))))).)))......))))).", -549.4),
        ("UCUUAACUUUCAAAGGCCUAUUCAGGGUGAUGAAUCCAUCCCAAUAAGAUUCAGAACCUUGAAUAGCCCCUUUAAAGGUUGGAA", "(((.((((((.(((((.(((((((((((..((((((...........))))))..)))))))))))..))))).))))))))).", -669.0),
        ("AGGUUCAUGGCGAGACGCUGCCCGGCGGCAGGAUUACCGGUGGACAGAUCGCCGAGCCC", ".(((((..(((((....(((.(((.(((........))).))).))).)))))))))).", -447.5),
        ("AACCAGUUUUUCAUAUUGGAGGUAAAAAAUAGUCAUGUUGAACAUAAAUAUGCAGAACUGGUG", ".(((((((((.((((((....((....((((....))))..))...)))))).))))))))).", -449.8),
        ("UCAGUGUCAUUUUUGUGAUUUGCAGCUAGUAAUCCUGGCCCAGUUGCAUAGUCACAAAAGUGAUCAUUGGCCGCUGUGC", "(((((((((((((((((((((((((((.((.......))..))))))).)))))))))))))).)))))).........", -691.0),
        ("AAGGAGGAAAAAUCGCACAGCAUUAACACCAGGACCUUUUGCAAGGAUAACAAUCUGGAUGCGCUGAGCGGCAGGACCUUCUA", ".((((((.....((((.((((.....(((((((.((((....)))).......))))).)).)))).)))).....)))))).", -599.4),
        ("GGCAUAAACCCGUAGAUCCGAUCUUGUGGUGAAGUAUAAUGCACAAGCUCGCUUCUAUGGGUCUGUGUC", "((((((.(((((((((..(((.((((((((........)).)))))).)))..))))))))).))))))", -498.1),
        ("CUGCCAUUGAGCGUAGCAAGGCGGCAACCGUUCUGGCUGCGGAGAAUGCCAAAAUGCUGGGGCUGCUGAAUCGAUUUGAGGUAC", ".((((.(..((((......((((((..(((((.((((..........)))).))))..)..))))))....)).))..))))).", -528.5),
        ("AGCGUGGCGUUGGACACAGUCCGUCUUCCAAGCGUAAGAAGCUGUCGUCGCCAGCA", ".((.((((....((((((((...((((.(....).)))).))))).))))))))).", -398.8),
        ("CGCCAAGUGGCAGACCGUCAUAACCGCAUAUCUACUAUAUGUCGUUUCUGGCCUGGGUAUUACCGCUGGUG", "(((((.((((...(((((((.(((.((((((.....)))))).)))..))))...)))....)))))))))", -569.1),
        ("ACCAUGCAGCAGUGAUUGUAAACAUCCUACACUCUCAGCUGUGAACAUAAGGUGGCUGGGAGAAGGGUGUUUACUCCCCCUGCCAUGGA", ".(((((..((((.(...(((((((((((...((((((((..(.........)..)))))))).)))))))))))...).))))))))).", -779.6),
        ("CGGGACGAGGGCUUCCGCCUGGCCACAGAAAUCAAAAAUGUCAGCGUGGUCCAGUGGAACGAAUGCCUGUACGAGCCG", "(((..((.((((((((((.(((((((.(....((....))....))))).))))))))).....))))...))..)))", -751.9),
        ("UGAAGAUGAGGGACCCUUGACUAUGUAUUUGGUGAUCUGCCUGGCAUCUGUCUCUUUUGUGUUUCUUCUUUG", ".(((((.((((.((....(((.((((....(((.....)))..))))..)))......)).)))).))))).", -609.1),
        ("AGCAGCAACGGGAGCAGCAGCAGCAUUCGCCGAUAAAUGAGCGAGAGUCCGAGUCUGCUGCUGGAACGCCUGUUAAUGCG", ".(((..((((((..(((((((((.(((((..(((............))))))))))))))))).....))))))..))).", -709.7),
        ("UCUGUGUGCUCUGAGCUUCUUUACAGUGUUGUCUUGUGGCAUGGAGAUCAAGCAGCAUUGUACAGGGCUAUCACAGCACACUGAACAGC", "((.(((((((.((((((.((.((((((((((.((((...(.....)..)))))))))))))).)))))..))).))))))).)).....", -682.6),
        ("GUCAAGAGUAAUGUCAAAGUGCUUACAGUGCAGGUAGUGAUUUAACAGAACCUACUGCAGUGAAGGCACUUGUAGCAUUAUAUUGAC", "(((((..(((((((..((((((((.((.(((((.(((.(.(((....)))))))))))).)).))))))))...))))))).)))))", -712.2),
        ("UGGUUAGUUUUGCAGGUUUGCAUCCAGCUGUAUAAUGUGUUGCUGUGCAAAUCCAUGCAAAACUGACUGU", ".(((((((((((((((((((((..((((..(((...)))..)))))))))).)).)))))))))))))..", -612.0),
        ("UGCUUUGCAGCCUUUGGAUUACGAGGAGCUGAAGCUUUUGGAGUUCCAAGUGAAUGCCAAGGAUGCUGGGCU", ".(((..(((..((((((.((((..((((((...........))))))..))))...)))))).)))..))).", -606.8),
        ("GACGGUUCUGUCUUUCGGAUUUUCAGUCACAGUUUCCUUUGUUCUGGCGUCUGUGUGGGAUAAUCCGAAAGAGAAACCCUU", "...((((.(.(((((((((((.((...(((((...((........))...)))))...)).))))))))))).)))))...", -674.2),
        ("CGCCAUGUCCUUGUCCAUGCUACACAGUCUGCCGCAAGUGGUGGCCACUGCCAUUGAGCGUAGCAAGGCGGCA", ".(((..(.((((((..(((((.((((((..(((((.....))))).))))....))))))).)))))))))).", -685.8),
        ("AGUCUUAACCUGGUGUUUGCUGAAACCUUCCAAGAAGCCCUUCCAGAAAUUAACAGCCAACCCAGAGACC", ".((((....((((.(((.((((.....(((...(((....)))..))).....)))).))))))))))).", -590.7),
    };
}
