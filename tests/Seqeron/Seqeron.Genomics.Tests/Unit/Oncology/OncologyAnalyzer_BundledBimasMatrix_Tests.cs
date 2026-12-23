// ONCO-MHC-001 / MHC-MATRIX-001 — the bundled BIMAS HLA class I coefficient tables (8- and 9-mer, 41 tables).
// Evidence: docs/Evidence/ONCO-MHC-001-Evidence.md (section "Bundled BIMAS tables"; MHC-MATRIX-001 shares this Evidence file)
// TestSpec: tests/TestSpecs/ONCO-MHC-001.md, tests/TestSpecs/MHC-MATRIX-001.md
// Oracle: tools/review/oracles/B26/bimas_tables.py (prints every number below)
//
// Sources:
//   Parker KC, Bednarek MA, Coligan JE (1994). J Immunol 152(1):163-175 (the BIMAS coefficient tables); the NIH BIMAS server
//     https://www-bimas.cit.nih.gov/molbio/hla_bind/ was NOT reachable from the build environment, so the values come from
//     epytope 4.0.1 (BSD-3-Clause, wheel sha256 5c7a9422...3c12), epytope/Data/pssms/bimas/mat/*.py: one dict per table,
//     ln(coefficient) per (0-based position, residue) and ln(final constant); epytope scores exp(sum ln c + ln con).
//   Conversion: exp(ln) is, for all 7,220 coefficients and 41 constants, a decimal with at most 2 significant digits
//     (max |ln(2-digit value) - epytope ln| = 4.95e-12), so the resource holds those decimals.
//   Independent whole-peptide scores (A*02:01 9-mers, BIMAS scores as printed by the authors): Shao G, Liu Q, Yang L (2020).
//     J Inflamm 17:10, doi:10.1186/s12950-020-00240-w, Table 1 (CC0): VLLLTTLLV 437.482, TLLVPAHLV 257.342,
//     LLTTLLVPA 19.425, SVLLLTTLL 6.916 (3 decimals).
//
// Parker anchors of the HLA-A*02:01 9-mer table: position 2 L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9 V 14, L 4.3, I 2.1, T 1.5;
// final constant 0.069. Hand check: NLVPMVATV = 0.069 * 72 (L2) * 2.3 (V6) * 14 (V9) = 159.9696.

using System.Globalization;
using System.Security.Cryptography;
using System.Text;
using BundledBimasAllele = Seqeron.Genomics.Oncology.OncologyAnalyzer.BundledBimasAllele;
using PmhcScoringMatrix = Seqeron.Genomics.Oncology.OncologyAnalyzer.PmhcScoringMatrix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_BundledBimasMatrix_Tests
{
    private const string Residues = "ACDEFGHIKLMNPQRSTVWY";

    // SHA-256 of the canonical dump printed by tools/review/oracles/B26/bimas_tables.py (147,719 bytes): one line per value,
    // "allele<TAB>length<TAB>position<TAB>residue<TAB>coefficient" (position 0 / CONST first, then positions 1..L with the residues
    // in the order ACDEFGHIKLMNPQRSTVWY; alleles ordinal, lengths ascending), computed from the epytope values.
    private const string CanonicalDumpSha256 = "b0fd5f28e28955071ed985e4f4da2fb666b57420fd8dbe40dfe67cf6b96c4359";

    private static PmhcScoringMatrix A0201 => OncologyAnalyzer.LoadBundledBimasMatrix("HLA-A*02:01", 9);

    #region The data: 41 tables, 7,220 coefficients + 41 constants

    // E1 — every value of every bundled table equals the epytope-derived value (hash of the full canonical dump).
    [Test]
    public void BundledTables_CanonicalDump_HasTheOracleSha256()
    {
        var dump = new StringBuilder();
        foreach (BundledBimasAllele allele in OncologyAnalyzer.GetBundledBimasAlleles())
        {
            foreach (int length in allele.Lengths)
            {
                PmhcScoringMatrix m = OncologyAnalyzer.LoadBundledBimasMatrix(allele.Allele, length);
                dump.Append(allele.Allele).Append('\t').Append(length).Append("\t0\tCONST\t").Append(Format(m.FinalConstant)).Append('\n');
                for (int pos = 0; pos < length; pos++)
                {
                    foreach (char aa in Residues)
                    {
                        dump.Append(allele.Allele).Append('\t').Append(length).Append('\t').Append(pos + 1).Append('\t')
                            .Append(aa).Append('\t').Append(Format(m.Rows[pos][aa])).Append('\n');
                    }
                }
            }
        }

        byte[] bytes = Encoding.ASCII.GetBytes(dump.ToString());
        Assert.That(bytes, Has.Length.EqualTo(147719), "size of the canonical dump (7,261 lines)");
        Assert.That(Convert.ToHexStringLower(SHA256.HashData(bytes)), Is.EqualTo(CanonicalDumpSha256));
    }

    private static string Format(double value) => value.ToString("R", CultureInfo.InvariantCulture);

    // E2 — 41 tables = 33 alleles (HLA-A 9, HLA-B 20, HLA-C 4); 9-mer for all, 8-mer for exactly these 8 (epytope names them).
    [Test]
    public void GetBundledBimasAlleles_Lists33Alleles_41Tables_8MerForEight()
    {
        IReadOnlyList<BundledBimasAllele> alleles = OncologyAnalyzer.GetBundledBimasAlleles();

        Assert.That(alleles, Has.Count.EqualTo(33));
        Assert.That(alleles.Sum(a => a.Lengths.Count), Is.EqualTo(41));
        Assert.That(alleles.Count(a => a.Allele.StartsWith("HLA-A*", StringComparison.Ordinal)), Is.EqualTo(9));
        Assert.That(alleles.Count(a => a.Allele.StartsWith("HLA-B*", StringComparison.Ordinal)), Is.EqualTo(20));
        Assert.That(alleles.Count(a => a.Allele.StartsWith("HLA-C*", StringComparison.Ordinal)), Is.EqualTo(4));
        Assert.That(alleles.All(a => a.Lengths.Contains(9)), Is.True, "every allele has a 9-mer table");
        Assert.That(alleles.Where(a => a.Lengths.Contains(8)).Select(a => a.Allele),
            Is.EqualTo(new[] { "HLA-B*08:01", "HLA-B*27:05", "HLA-B*35:01", "HLA-B*39:01", "HLA-B*40:06", "HLA-B*51:01", "HLA-B*51:02", "HLA-B*52:01" }));
        Assert.That(alleles.All(a => a.Lengths.SequenceEqual(a.Lengths.OrderBy(l => l))), Is.True, "lengths ascending");
        Assert.That(alleles.Select(a => a.Allele), Is.Ordered.Using<string>(StringComparer.Ordinal), "ordinal order");
        Assert.That(alleles.Select(a => a.Allele), Does.Contain("HLA-A*02:01").And.Contain("HLA-C*07:02"));
    }

    // E3 — the two labels that are not standard two-field alleles are kept as epytope names them.
    [Test]
    public void GetBundledBimasAlleles_NonStandardLabels_AreTheGroupLevelB40AndEpytopesB0401()
    {
        var names = OncologyAnalyzer.GetBundledBimasAlleles().Select(a => a.Allele).ToList();
        Assert.That(names, Does.Contain("HLA-B*40").And.Contain("HLA-B*40:01").And.Contain("HLA-B*04:01"));

        // B*40 (two-digit table) and B*40:01 are two different 9-mer tables (BIMAS 'B 40' / 'B_4001'): position 1 A = 2 vs 1.
        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix("HLA-B*40", 9).Rows[0]['A'], Is.EqualTo(2.0));
        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix("HLA-B*40:01", 9).Rows[0]['A'], Is.EqualTo(1.0));
        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix("HLA-B*40", 9).Rows[8]['L'], Is.EqualTo(5.0));
        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix("HLA-B*40:01", 9).Rows[8]['L'], Is.EqualTo(40.0));
    }

    // E4 — shape of every table: L rows x 20 standard residues, positive coefficients, one of the 7 constants of the data set.
    [Test]
    public void EveryBundledTable_HasLRowsOfTwentyPositiveCoefficients_AndOneOfTheKnownConstants()
    {
        double[] constants = { 0.002, 0.01, 0.05, 0.069, 0.1, 0.2, 1.0 };
        int tables = 0;
        foreach (BundledBimasAllele allele in OncologyAnalyzer.GetBundledBimasAlleles())
        {
            foreach (int length in allele.Lengths)
            {
                PmhcScoringMatrix m = OncologyAnalyzer.LoadBundledBimasMatrix(allele.Allele, length);
                Assert.That(m.Rows, Has.Count.EqualTo(length), $"{allele.Allele}/{length}");
                Assert.That(constants, Does.Contain(m.FinalConstant), $"{allele.Allele}/{length} constant");
                foreach (var row in m.Rows)
                {
                    Assert.That(row.Keys.OrderBy(k => k), Is.EqualTo(Residues.ToCharArray()), $"{allele.Allele}/{length}");
                    Assert.That(row.Values.All(v => v >= 0.003 && v <= 200.0), Is.True, $"{allele.Allele}/{length} range (min 0.003, max 200)");
                }

                tables++;
            }
        }

        Assert.That(tables, Is.EqualTo(41));
    }

    #endregion

    #region Parker anchors and whole-peptide scores

    // A1 — the published A*02:01 9-mer anchor coefficients (Parker 1994 / BIMAS) and the final constant.
    [TestCase(1, 'L', 72.0)]
    [TestCase(1, 'M', 52.0)]
    [TestCase(1, 'I', 9.9)]
    [TestCase(1, 'V', 6.3)]
    [TestCase(1, 'Q', 7.3)]
    [TestCase(8, 'V', 14.0)]
    [TestCase(8, 'L', 4.3)]
    [TestCase(8, 'I', 2.1)]
    [TestCase(8, 'T', 1.5)]
    public void A0201_NineMer_ParkerAnchorCoefficients(int zeroBasedPosition, char residue, double coefficient)
    {
        Assert.That(A0201.Rows[zeroBasedPosition][residue], Is.EqualTo(coefficient),
            $"A*02:01 9-mer, position {zeroBasedPosition + 1}, {residue}");
    }

    [Test]
    public void A0201_NineMer_FinalConstantIs0_069()
    {
        Assert.That(A0201.FinalConstant, Is.EqualTo(0.069));
        Assert.That(A0201.Rows, Has.Count.EqualTo(9));
    }

    // A2 — BIMAS scores by the epytope formula exp(sum ln c + ln con) (oracle column 1) and by the exact decimal product (column 2);
    // NLVPMVATV is hand-derivable: 0.069 * 72 * 2.3 * 14 = 159.9696.
    [TestCase("HLA-A*02:01", "NLVPMVATV", 159.96960000215304, 159.9696)]
    [TestCase("HLA-A*02:01", "GILGFVFTL", 550.9267897319004, 550.926789732)]
    [TestCase("HLA-A*02:01", "SLYNTVATL", 157.2272640021258, 157.227264)]
    [TestCase("HLA-A*02:01", "SYFPEITHI", 0.012330990000028479, 0.01233099)]
    [TestCase("HLA-A*02:01", "IVGAETFYV", 330.0329340036837, 330.032934)]
    [TestCase("HLA-A*01:01", "VTEHDTLLY", 562.499999997427, 562.5)]
    [TestCase("HLA-B*07:02", "TPRVTGGGA", 19.999999999920167, 20.0)]
    [TestCase("HLA-B*27:05", "RRKWRRWHL", 5999.999999998845, 6000.0)]
    public void PredictBindingHalfLifeBimas_NineMers_MatchTheEpytopeFormula(string allele, string peptide, double epytopeScore, double decimalProduct)
    {
        double score = OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, OncologyAnalyzer.LoadBundledBimasMatrix(allele, 9));

        Assert.That(score, Is.EqualTo(decimalProduct).Within(Math.Abs(decimalProduct) * 1e-12), $"{allele} {peptide}: exact decimal product");
        Assert.That(score, Is.EqualTo(epytopeScore).Within(Math.Abs(epytopeScore) * 1e-9), $"{allele} {peptide}: epytope exp(sum ln) (ln stored to 12 digits)");
    }

    [TestCase("HLA-B*08:01", "FLRGRAYG", 0.799999999995368, 0.8)]
    [TestCase("HLA-B*35:01", "TPGPGVRY", 39.999999999842544, 40.0)]
    public void PredictBindingHalfLifeBimas_EightMers_MatchTheEpytopeFormula(string allele, string peptide, double epytopeScore, double decimalProduct)
    {
        double score = OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, OncologyAnalyzer.LoadBundledBimasMatrix(allele, 8));

        Assert.That(score, Is.EqualTo(decimalProduct).Within(Math.Abs(decimalProduct) * 1e-12));
        Assert.That(score, Is.EqualTo(epytopeScore).Within(Math.Abs(epytopeScore) * 1e-9));
    }

    // A3 — INDEPENDENT whole-peptide BIMAS scores printed by Shao, Liu & Yang (J Inflamm 17:10, 2020), Table 1, HLA-A*0201 9-mers
    // (three decimals); the code must reproduce them from the bundled table.
    [TestCase("VLLLTTLLV", 437.482)]
    [TestCase("TLLVPAHLV", 257.342)]
    [TestCase("LLTTLLVPA", 19.425)]
    [TestCase("SVLLLTTLL", 6.916)]
    public void PredictBindingHalfLifeBimas_A0201_ReproducesPublishedBimasScores(string peptide, double publishedScore)
    {
        Assert.That(OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, A0201), Is.EqualTo(publishedScore).Within(0.0005),
            $"{peptide}: BIMAS score printed in the paper (3 decimals)");
    }

    // A4 — lower-case peptides are scored like upper case (existing BIMAS scorer contract), and the ranking follows the score.
    [Test]
    public void PredictBindingHalfLifeBimas_LowerCasePeptide_EqualsUpperCase()
    {
        Assert.That(OncologyAnalyzer.PredictBindingHalfLifeBimas("nlvpmvatv", A0201),
            Is.EqualTo(OncologyAnalyzer.PredictBindingHalfLifeBimas("NLVPMVATV", A0201)));
    }

    // A5 — a 9-mer matrix cannot score an 8-mer (existing length contract of the scorer).
    [Test]
    public void PredictBindingHalfLifeBimas_PeptideLengthDiffersFromTable_Throws()
    {
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictBindingHalfLifeBimas("NLVPMVAT", A0201));
    }

    #endregion

    #region Allele names, errors, sharing

    // N1 — spellings of one allele resolve to the same (shared) matrix.
    [TestCase("HLA-A*02:01")]
    [TestCase("A*02:01")]
    [TestCase("HLA-A0201")]
    [TestCase("HLA-A*0201")]
    [TestCase("A_0201")]
    [TestCase("hla-a*02:01")]
    [TestCase("  HLA-A*02:01  ")]
    [TestCase("HLA-A*02:01:01")]
    [TestCase("HLA-A*02:01:01:02")]
    [TestCase("HLA-A02:01")]
    public void LoadBundledBimasMatrix_AlleleSpellings_ResolveToTheSameTable(string spelling)
    {
        PmhcScoringMatrix m = OncologyAnalyzer.LoadBundledBimasMatrix(spelling, 9);

        Assert.That(m.FinalConstant, Is.EqualTo(0.069));
        Assert.That(m.Rows, Is.SameAs(A0201.Rows), "one parse, shared immutable instance");
    }

    [TestCase("HLA-C*03:01", "HLA-C*03:01")]
    [TestCase("HLA-Cw*03:01", "HLA-C*03:01")]
    [TestCase("Cw0301", "HLA-C*03:01")]
    [TestCase("B_2705", "HLA-B*27:05")]
    [TestCase("HLA-B*40", "HLA-B*40")]
    public void LoadBundledBimasMatrix_LocusSpellings(string spelling, string canonical)
    {
        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix(spelling, 9).Rows,
            Is.SameAs(OncologyAnalyzer.LoadBundledBimasMatrix(canonical, 9).Rows));
    }

    // N2 — unknown alleles / lengths: ArgumentException that names the supported set.
    [Test]
    public void LoadBundledBimasMatrix_UnsupportedLength_ThrowsAndNamesTheLengths()
    {
        foreach (int length in new[] { -1, 0, 7, 10, 11, 15 })
        {
            ArgumentException ex = Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.LoadBundledBimasMatrix("HLA-A*02:01", length), $"length {length}")!;
            Assert.That(ex.GetType(), Is.EqualTo(typeof(ArgumentException)));
            Assert.That(ex.ParamName, Is.EqualTo("peptideLength"));
            Assert.That(ex.Message, Does.Contain("8 and 9"));
        }
    }

    [TestCase("HLA-A*29:02")]
    [TestCase("HLA-A*02")]
    [TestCase("HLA-B*57:01")]
    [TestCase("HLA-DRB1*01:01")]
    [TestCase("H-2-Kb")]
    [TestCase("")]
    [TestCase("garbage")]
    [TestCase("HLA-A*02:01N")]
    public void LoadBundledBimasMatrix_UnknownAllele_ThrowsAndListsTheBundledAlleles(string allele)
    {
        ArgumentException ex = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.LoadBundledBimasMatrix(allele, 9))!;

        Assert.That(ex.GetType(), Is.EqualTo(typeof(ArgumentException)));
        Assert.That(ex.ParamName, Is.EqualTo("allele"));
        Assert.That(ex.Message, Does.Contain("HLA-A*02:01 (9)").And.Contain("HLA-B*08:01 (8/9)").And.Contain("HLA-C*07:02 (9)"));
    }

    [Test]
    public void LoadBundledBimasMatrix_AlleleWithoutTableOfThatLength_ThrowsAndNamesTheAvailableLengths()
    {
        ArgumentException ex = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.LoadBundledBimasMatrix("HLA-A*02:01", 8))!;
        Assert.That(ex.ParamName, Is.EqualTo("peptideLength"));
        Assert.That(ex.Message, Does.Contain("HLA-A*02:01").And.Contain("length(s) 9").And.Contain("not 8"));

        Assert.That(OncologyAnalyzer.LoadBundledBimasMatrix("HLA-B*08:01", 8).Rows, Has.Count.EqualTo(8));
    }

    [Test]
    public void LoadBundledBimasMatrix_NullAllele_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.LoadBundledBimasMatrix(null!, 9));
    }

    // N3 — the shared matrix is immutable through its interfaces.
    [Test]
    public void LoadBundledBimasMatrix_ReturnedMatrix_IsReadOnly()
    {
        PmhcScoringMatrix m = A0201;

        Assert.That(m.Rows, Is.InstanceOf<System.Collections.ObjectModel.ReadOnlyCollection<IReadOnlyDictionary<char, double>>>());
        Assert.That(m.Rows[1], Is.InstanceOf<System.Collections.ObjectModel.ReadOnlyDictionary<char, double>>());
        Assert.Throws<NotSupportedException>(() => ((IDictionary<char, double>)m.Rows[1])['L'] = 1.0);
        Assert.Throws<NotSupportedException>(() => ((IList<IReadOnlyDictionary<char, double>>)m.Rows).Add(m.Rows[0]));
        Assert.That(A0201.Rows[1]['L'], Is.EqualTo(72.0));
    }

    // N4 — concurrent first/next calls see one consistent table set.
    [Test]
    public void LoadBundledBimasMatrix_ConcurrentCalls_AreConsistent()
    {
        double expected = OncologyAnalyzer.PredictBindingHalfLifeBimas("NLVPMVATV", A0201);
        var results = new double[64];

        Parallel.For(0, results.Length, i =>
        {
            results[i] = i % 2 == 0
                ? OncologyAnalyzer.PredictBindingHalfLifeBimas("NLVPMVATV", OncologyAnalyzer.LoadBundledBimasMatrix("HLA-A*02:01", 9))
                : OncologyAnalyzer.GetBundledBimasAlleles().Count;
        });

        for (int i = 0; i < results.Length; i++)
        {
            Assert.That(results[i], Is.EqualTo(i % 2 == 0 ? expected : 33.0), $"call {i}");
        }
    }

    // N5 — GetBundledBimasAlleles returns the one shared read-only list.
    [Test]
    public void GetBundledBimasAlleles_IsOneSharedReadOnlyList()
    {
        IReadOnlyList<BundledBimasAllele> list = OncologyAnalyzer.GetBundledBimasAlleles();

        Assert.That(OncologyAnalyzer.GetBundledBimasAlleles(), Is.SameAs(list));
        Assert.Throws<NotSupportedException>(() => ((IList<BundledBimasAllele>)list).Add(list[0]));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)list[0].Lengths).Add(10));
    }

    #endregion
}
