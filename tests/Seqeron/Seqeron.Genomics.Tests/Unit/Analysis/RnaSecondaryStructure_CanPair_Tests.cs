// RNA-PAIR-001 — RNA Base Pairing
// Evidence: docs/Evidence/RNA-PAIR-001-Evidence.md
// TestSpec: tests/TestSpecs/RNA-PAIR-001.md
// Source: Crick FHC (1966) J Mol Biol 19(2):548-555 (G-U wobble); Wikipedia Base pair (A-U/G-C
//         canonical Watson-Crick); IUPAC-IUB (1970) Biochemistry 9(20):4022-4027 + Biopython
//         complement_rna (RNA complement A->U, U->A, G->C, C->G, T->A); ViennaRNA 2.7 default pair
//         matrix (model.c BP_ENCODING_DEFAULT) with T encoded as U (alphabet.c vrna_nucleotide_encode).

using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_CanPair_Tests
{
    #region CanPair

    // M1 — Canonical Watson-Crick pairs. Evidence: Wikipedia Base pair — canonical RNA pairs are A•U and G•C.
    [Test]
    public void CanPair_WatsonCrickPairs_ReturnsTrue()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('A', 'U'), Is.True, "A-U is a canonical Watson-Crick pair (2 H-bonds)");
            Assert.That(CanPair('U', 'A'), Is.True, "U-A is the same Watson-Crick pair as A-U");
            Assert.That(CanPair('G', 'C'), Is.True, "G-C is a canonical Watson-Crick pair (3 H-bonds)");
            Assert.That(CanPair('C', 'G'), Is.True, "C-G is the same Watson-Crick pair as G-C");
        });
    }

    // M2 — G:U wobble pairs. Evidence: Crick (1966) wobble hypothesis; G-U is the standard RNA wobble pair.
    [Test]
    public void CanPair_WobblePairs_ReturnsTrue()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('G', 'U'), Is.True, "G-U is the standard RNA wobble pair (Crick 1966)");
            Assert.That(CanPair('U', 'G'), Is.True, "U-G is the same wobble pair as G-U (Crick 1966)");
        });
    }

    // M3 — Non-pairing combinations. Evidence: Crick (1966)/pairing rules — A pairs only with U, C only with G.
    [Test]
    public void CanPair_NonPairs_ReturnsFalse()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('A', 'A'), Is.False, "A-A does not pair");
            Assert.That(CanPair('A', 'G'), Is.False, "A pairs only with U, not G");
            Assert.That(CanPair('A', 'C'), Is.False, "A pairs only with U, not C");
            Assert.That(CanPair('C', 'U'), Is.False, "C pairs only with G, not U");
            Assert.That(CanPair('G', 'G'), Is.False, "G-G does not pair");
            Assert.That(CanPair('C', 'C'), Is.False, "C-C does not pair");
        });
    }

    // S1 — Case-insensitivity. Evidence: normalization contract; lower/upper denote the same nucleotide.
    [Test]
    public void CanPair_LowercaseInput_SameAsUppercase()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('a', 'u'), Is.True, "lowercase a-u must pair like A-U");
            Assert.That(CanPair('g', 'c'), Is.True, "lowercase g-c must pair like G-C");
            Assert.That(CanPair('g', 'u'), Is.True, "lowercase g-u must pair like G-U wobble");
            Assert.That(CanPair('a', 'g'), Is.False, "lowercase a-g must not pair");
        });
    }

    // S2 — DNA thymine is read as uracil. Evidence: ViennaRNA 2.7 src/ViennaRNA/sequences/alphabet.c
    //      vrna_nucleotide_encode ("make T and U equivalent") + model.c BP_ENCODING_DEFAULT; confirmed
    //      numerically with the RNA Python package: md.pair[enc('A')][enc('T')] = 5 (AU),
    //      [enc('G')][enc('T')] = 3 (GU), [enc('T')][enc('A')] = 6 (UA), [enc('T')][enc('G')] = 4 (UG).
    //      Consistent with GetComplement('T') = 'A' (Biopython complement_rna) and the MFE engine.
    [Test]
    public void CanPair_DnaT_TreatedAsU()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('A', 'T'), Is.True, "A-T pairs as A-U (ViennaRNA pair type 5)");
            Assert.That(CanPair('T', 'A'), Is.True, "T-A pairs as U-A (ViennaRNA pair type 6)");
            Assert.That(CanPair('G', 'T'), Is.True, "G-T pairs as the G-U wobble (ViennaRNA pair type 3)");
            Assert.That(CanPair('t', 'g'), Is.True, "t-g pairs as the U-G wobble (case-insensitive)");
            Assert.That(CanPair('C', 'T'), Is.False, "C-T is not a pair (C-U is not a pair)");
            Assert.That(CanPair('T', 'T'), Is.False, "T-T is not a pair (U-U is not a pair)");
            Assert.That(CanPair('T', 'U'), Is.False, "T-U is not a pair (both encode uracil)");
            Assert.That(GetBasePairType('A', 'T'), Is.EqualTo(BasePairType.WatsonCrick), "A-T is Watson-Crick");
            Assert.That(GetBasePairType('T', 'G'), Is.EqualTo(BasePairType.Wobble), "T-G is the U-G wobble");
        });
    }

    // S2b — Full truth table vs the ViennaRNA default model (reference implementation).
    //      Oracle: RNA 2.7.2 Python, md = RNA.md(); pairs = {(a,b) | md.pair[enc(a)][enc(b)] != 0} over
    //      the alphabet "ACGUTacgutNnXxRYI-." → exactly 40 ordered pairs, all combinations of
    //      {A,a}×{U,u,T,t}, {G,g}×{C,c}, {G,g}×{U,u,T,t} and their reverses; IUPAC codes, N, X, I (inosine),
    //      gap and dot never pair (encoded 0). Types: CG/GC/AU/UA → WatsonCrick, GU/UG → Wobble.
    [Test]
    public void CanPair_TruthTable_MatchesViennaRnaDefaultModel()
    {
        const string alphabet = "ACGUTacgutNnXxRYI-.";
        static char Norm(char c) { c = char.ToUpperInvariant(c); return c == 'T' ? 'U' : c; }
        var wc = new HashSet<string> { "AU", "UA", "GC", "CG" };
        var wobble = new HashSet<string> { "GU", "UG" };
        int pairing = 0;
        Assert.Multiple(() =>
        {
            foreach (char x in alphabet)
            {
                foreach (char y in alphabet)
                {
                    string key = $"{Norm(x)}{Norm(y)}";
                    BasePairType? expected = wc.Contains(key) ? BasePairType.WatsonCrick
                        : wobble.Contains(key) ? BasePairType.Wobble : null;
                    Assert.That(GetBasePairType(x, y), Is.EqualTo(expected), $"type({x},{y})");
                    Assert.That(CanPair(x, y), Is.EqualTo(expected != null), $"CanPair({x},{y})");
                    if (CanPair(x, y)) pairing++;
                }
            }
        });
        Assert.That(pairing, Is.EqualTo(40), "ViennaRNA md.pair yields exactly 40 pairing ordered pairs over this alphabet");
    }

    // S2c — Downstream contract: callers that pair via CanPair treat T exactly as U.
    //      ViennaRNA RNA.fold gives identical results for the U and T forms
    //      (GGGAUAAAAAUAUCCC / GGGATAAAAATATCCC → ((((((....)))))), dangles=0 −6.10 both;
    //      GGGAAAUCCC / GGGAAATCCC → (((....))) −2.50 both). Before the fix the simplified partition
    //      function gave Z = 1044.12 (U) vs 407.70 (T), and FindStemLoops/PredictStructure found
    //      "(((..........)))" −0.02 for the T form instead of the U form's "((((((....))))))" −6.05.
    [Test]
    public void DownstreamPairing_DnaT_SameAsRnaU()
    {
        var zU = CalculatePartitionFunction("GGGAAAUCCC").PartitionFunction;
        var zT = CalculatePartitionFunction("GGGAAATCCC").PartitionFunction;
        var slU = FindStemLoops("GGGAUAAAAAUAUCCC").OrderBy(x => x.TotalFreeEnergy).First();
        var slT = FindStemLoops("GGGATAAAAATATCCC").OrderBy(x => x.TotalFreeEnergy).First();
        var psT = PredictStructure("GGGATAAAAATATCCC");
        Assert.Multiple(() =>
        {
            Assert.That(zT, Is.EqualTo(zU).Within(1e-9), "partition function: T must be read as U");
            Assert.That(slT.DotBracketNotation, Is.EqualTo("((((((....))))))"), "stem-loop must include A-T pairs");
            Assert.That(slT.TotalFreeEnergy, Is.EqualTo(slU.TotalFreeEnergy).Within(1e-9), "same Turner energy as the U form");
            Assert.That(psT.DotBracket, Is.EqualTo("((((((....))))))"));
            Assert.That(psT.Sequence, Is.EqualTo("GGGAUAAAAAUAUCCC"), "PredictStructure returns the normalised RNA sequence");
        });
    }

    // C1 — Out-of-range characters. Evidence: robustness — bounds-checked lookup returns false, no exception.
    [Test]
    public void CanPair_OutOfRangeChar_ReturnsFalse()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CanPair('A', 'Ѐ'), Is.False, "non-ASCII base does not pair and must not throw");
            Assert.That(CanPair('5', 'U'), Is.False, "digit is not a base and does not pair");
        });
    }

    #endregion

    #region GetBasePairType

    // M4 — Watson-Crick type. Evidence: Wikipedia Base pair — A•U and G•C are the canonical WC pairs.
    [Test]
    public void GetBasePairType_WatsonCrick_ReturnsWatsonCrick()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetBasePairType('A', 'U'), Is.EqualTo(BasePairType.WatsonCrick), "A-U is Watson-Crick");
            Assert.That(GetBasePairType('U', 'A'), Is.EqualTo(BasePairType.WatsonCrick), "U-A is Watson-Crick");
            Assert.That(GetBasePairType('G', 'C'), Is.EqualTo(BasePairType.WatsonCrick), "G-C is Watson-Crick");
            Assert.That(GetBasePairType('C', 'G'), Is.EqualTo(BasePairType.WatsonCrick), "C-G is Watson-Crick");
        });
    }

    // M5 — Wobble type (INV-04). Evidence: Crick (1966); wobble does NOT follow Watson-Crick rules.
    [Test]
    public void GetBasePairType_Wobble_ReturnsWobble()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetBasePairType('G', 'U'), Is.EqualTo(BasePairType.Wobble), "G-U is Wobble, not Watson-Crick (Crick 1966)");
            Assert.That(GetBasePairType('U', 'G'), Is.EqualTo(BasePairType.Wobble), "U-G is Wobble, not Watson-Crick (Crick 1966)");
        });
    }

    // M6 — Non-pairs return null. Evidence: pairing rules — A only with U, C only with G.
    [Test]
    public void GetBasePairType_NonPairs_ReturnsNull()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetBasePairType('A', 'A'), Is.Null, "A-A is not a pair");
            Assert.That(GetBasePairType('A', 'G'), Is.Null, "A-G is not a pair");
            Assert.That(GetBasePairType('C', 'U'), Is.Null, "C-U is not a pair");
        });
    }

    #endregion

    #region GetComplement

    // M7 — RNA complement of standard bases. Evidence: IUPAC-IUB (1970) + Biopython complement_rna
    //      (CGAUT -> GCUAA, i.e. C->G, G->C, A->U, U->A, T->A).
    [Test]
    public void GetComplement_StandardBases_ReturnsRnaComplement()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetComplement('A'), Is.EqualTo('U'), "complement of A is U in RNA");
            Assert.That(GetComplement('U'), Is.EqualTo('A'), "complement of U is A");
            Assert.That(GetComplement('G'), Is.EqualTo('C'), "complement of G is C");
            Assert.That(GetComplement('C'), Is.EqualTo('G'), "complement of C is G");
            Assert.That(GetComplement('T'), Is.EqualTo('A'), "T treated as U; complement is A (Biopython complement_rna)");
        });
    }

    // S3 — IUPAC degenerate complements. Evidence: IUPAC-IUB (1970) Biochemistry 9(20):4022-4027,
    //      via Wikipedia "Nucleic acid notation" full complement table:
    //      W<->W, S<->S, M<->K, K<->M, R<->Y, Y<->R, B<->V, V<->B, D<->H, H<->D, N<->N.
    //      All 11 degenerate branches of GetRnaComplementBase are exercised against the sourced table.
    [Test]
    public void GetComplement_IupacDegenerate_ReturnsExpected()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetComplement('N'), Is.EqualTo('N'), "N (any) complements to N");
            Assert.That(GetComplement('R'), Is.EqualTo('Y'), "R (A|G purine) complements to Y (C|U pyrimidine)");
            Assert.That(GetComplement('Y'), Is.EqualTo('R'), "Y (C|U) complements to R (A|G)");
            Assert.That(GetComplement('W'), Is.EqualTo('W'), "W (weak, A|U) is self-complementary");
            Assert.That(GetComplement('S'), Is.EqualTo('S'), "S (strong, G|C) is self-complementary");
            Assert.That(GetComplement('M'), Is.EqualTo('K'), "M (amino, A|C) complements to K (keto, G|U)");
            Assert.That(GetComplement('K'), Is.EqualTo('M'), "K (keto, G|U) complements to M (amino, A|C)");
            Assert.That(GetComplement('B'), Is.EqualTo('V'), "B (not A, C|G|U) complements to V (not U, A|C|G)");
            Assert.That(GetComplement('V'), Is.EqualTo('B'), "V (not U, A|C|G) complements to B (not A, C|G|U)");
            Assert.That(GetComplement('D'), Is.EqualTo('H'), "D (not C, A|G|U) complements to H (not G, A|C|U)");
            Assert.That(GetComplement('H'), Is.EqualTo('D'), "H (not G, A|C|U) complements to D (not C, A|G|U)");
        });
    }

    // S3b — Lowercase IUPAC degenerate complements preserve case mapping (normalization contract).
    // Evidence: same IUPAC-IUB table; GetRnaComplementBase accepts lowercase via 'X' or 'x' arms.
    [Test]
    public void GetComplement_LowercaseIupacDegenerate_ReturnsExpected()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetComplement('r'), Is.EqualTo('Y'), "lowercase r complements to Y");
            Assert.That(GetComplement('n'), Is.EqualTo('N'), "lowercase n complements to N");
            Assert.That(GetComplement('k'), Is.EqualTo('M'), "lowercase k complements to M");
        });
    }

    // S3c — Non-IUPAC characters pass through unchanged (Core helper contract).
    // Evidence: doc 6.1 "Non-IUPAC char in GetComplement -> passed through unchanged".
    [Test]
    public void GetComplement_NonIupacChar_PassesThroughUnchanged()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetComplement('-'), Is.EqualTo('-'), "gap character passes through unchanged");
            Assert.That(GetComplement('X'), Is.EqualTo('X'), "non-IUPAC 'X' passes through unchanged");
        });
    }

    #endregion

    #region Invariants (property-based)

    // M8 — Symmetry (INV-01, INV-02): pairing is reciprocal. Evidence: Wikipedia Base pair — a pair is between
    //      two complementary bases; A•U ≡ U•A. Verified over the full RNA alphabet cross-product.
    [Test]
    public void CanPair_And_Type_AreSymmetric()
    {
        const string alphabet = "ACGUTacgutNR-";
        Assert.Multiple(() =>
        {
            foreach (char x in alphabet)
            {
                foreach (char y in alphabet)
                {
                    Assert.That(CanPair(x, y), Is.EqualTo(CanPair(y, x)),
                        $"CanPair must be symmetric for ({x},{y})");
                    Assert.That(GetBasePairType(x, y), Is.EqualTo(GetBasePairType(y, x)),
                        $"GetBasePairType must be symmetric for ({x},{y})");
                }
            }
        });
    }

    // M9 — Consistency (INV-03): CanPair is true iff GetBasePairType is non-null.
    //      Evidence: a pair exists iff it has a defined type (shared classification). Full cross-product.
    [Test]
    public void CanPair_AgreesWith_GetBasePairType()
    {
        const string alphabet = "ACGUTacgutNR-";
        Assert.Multiple(() =>
        {
            foreach (char x in alphabet)
            {
                foreach (char y in alphabet)
                {
                    bool canPair = CanPair(x, y);
                    bool hasType = GetBasePairType(x, y) is not null;
                    Assert.That(canPair, Is.EqualTo(hasType),
                        $"CanPair and (type != null) must agree for ({x},{y})");
                }
            }
        });
    }

    // D1 — one pair rule. The three encodings of the pair set (CanPair/GetBasePairType, TurnerModel.PairType,
    //      Turner2004InteriorLoopTables.PairType) must equal the hard-coded rule for every 16-bit char against every
    //      pairing letter (both orders) and for the full 10x10 letter cross-product. Expected rule (ViennaRNA default pair
    //      set, T = U, case-insensitive): AU/UA/CG/GC = Watson-Crick (types 5/6/1/2), GU/UG = wobble (types 3/4), else none (7).
    //      The expected values below were recorded from the pre-refactor behaviour (0..65535 sweep).
    [Test]
    public void PairRule_ExhaustiveCharSweep_AllEncodingsEqualHardCodedRule()
    {
        const string letters = "ACGUTacgut";
        static int Code(char c) => c switch
        {
            'A' or 'a' => 1, 'C' or 'c' => 2, 'G' or 'g' => 3, 'U' or 'u' or 'T' or 't' => 4, _ => 0
        };
        static int Expected(char a, char b) => (Code(a), Code(b)) switch
        {
            (2, 3) => 1, (3, 2) => 2, (3, 4) => 3, (4, 3) => 4, (1, 4) => 5, (4, 1) => 6, _ => 7
        };

        int checkedPairs = 0;
        var failures = new List<string>();
        void Check(char a, char b)
        {
            int type = Expected(a, b);
            bool pairs = type != 7;
            BasePairType? kind = type switch
            {
                1 or 2 or 5 or 6 => BasePairType.WatsonCrick,
                3 or 4 => BasePairType.Wobble,
                _ => null
            };
            checkedPairs++;
            if (CanPair(a, b) != pairs) failures.Add($"CanPair U+{(int)a:X4},U+{(int)b:X4}");
            if (GetBasePairType(a, b) != kind) failures.Add($"GetBasePairType U+{(int)a:X4},U+{(int)b:X4}");
            if (Turner2004InteriorLoopTables.PairType(a, b) != type) failures.Add($"Tables.PairType U+{(int)a:X4},U+{(int)b:X4}");
            if (TurnerModel.PairType(TurnerModel.CodeOf(a), TurnerModel.CodeOf(b)) != type) failures.Add($"TurnerModel.PairType U+{(int)a:X4},U+{(int)b:X4}");
            if (TurnerModel.CanPair(TurnerModel.CodeOf(a), TurnerModel.CodeOf(b)) != pairs) failures.Add($"TurnerModel.CanPair U+{(int)a:X4},U+{(int)b:X4}");
        }

        for (int c = 0; c <= 0xFFFF; c++)
        {
            foreach (char l in letters)
            {
                Check((char)c, l);
                Check(l, (char)c);
            }
        }
        foreach (char a in letters)
            foreach (char b in letters)
                Check(a, b);

        Assert.That(failures, Is.Empty, string.Join("; ", failures.Take(10)));
        Assert.That(checkedPairs, Is.EqualTo(2 * 65536 * letters.Length + letters.Length * letters.Length));
    }

    #endregion
}
