// MHC-WEIGHTS-001 — allele_sequences.csv reader, allele-name normalisation and peptide validation (M20, M21, M22)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 point 9, S4 point 1, S5 point 1, Stage A A11/A12,
//           "U2 addendum" 2 and 4 — which supersede the Evidence recommendation M13)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M20, M21, M22; INV-8, INV-9; ASM-3, ASM-4)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) common.normalize_allele_name (mhcgnomes),
//         class1_affinity_predictor.predict_to_dataframe (peptides upper-cased, then matched against
//         ^[ACDEFGHIKLMNPQRSTVWY]+$, supported length range (5, 15)) https://pypi.org/project/mhcflurry/
//         allele_sequences.csv of models_class1_pan.selected.20200610 (S4 point 1: allele,sequence; 37 residues;
//         HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA) and of the 2.3.0 release (S5 point 1: 39 residues).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py names (TestData/Mhcflurry/
//         mhc_weights_allele_names_oracle.jsonl.gz, column normalized_no_alias = use_allele_aliases=False) and
//         synthetic/real (rows kind="peptide_valid" and kind="affinity_invalid").
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_Names_Tests
{
    private const string Header = "allele,sequence";

    /// <summary>
    /// ASM-3 + ASM-4: the expectation is the oracle's <c>normalized_no_alias</c> (the IMGT alias table of mhcgnomes
    /// is NOT applied, because the pseudosequence lookup is keyed on the weights' own allele_sequences.csv), and
    /// non-HLA names (mouse H-2, class II) are out of scope and return null.
    /// </summary>
    private static string? Expected(JsonElement row)
    {
        JsonElement value = row.GetProperty("normalized_no_alias");
        if (value.ValueKind == JsonValueKind.Null) { return null; }
        string normalized = value.GetString()!;
        return normalized.StartsWith("HLA-", StringComparison.Ordinal) ? normalized : null;
    }

    private static IReadOnlyDictionary<string, string> ReadSequences(string csv)
    {
        using var reader = new StringReader(csv);
        return MhcflurryWeightPack.ReadAlleleSequences(reader);
    }

    #region ReadAlleleSequences(TextReader)

    // M20 — the synthetic allele_sequences.csv (same layout as the released one, S2 point 2 / S4 point 1): four
    // allele,sequence rows of 37 residues each, including the two published pseudosequences.
    [Test]
    public void ReadAlleleSequences_TinyTable_ReturnsFourThirtySevenResidueSequences()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var reader = new StreamReader(Path.Combine(dir.ModelDirectory, "allele_sequences.csv"));

        var sequences = MhcflurryWeightPack.ReadAlleleSequences(reader);

        Assert.Multiple(() =>
        {
            Assert.That(sequences, Has.Count.EqualTo(4), "The synthetic table carries four alleles.");
            Assert.That(sequences["HLA-A*02:01"], Is.EqualTo(MhcflurryPackTestData.A0201),
                "HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA (S4 point 1).");
            Assert.That(sequences["HLA-B*07:02"], Is.EqualTo(MhcflurryPackTestData.B0702),
                "HLA-B*07:02 -> YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA (S4 point 1).");
            foreach ((string allele, string sequence) in sequences)
            {
                Assert.That(sequence, Has.Length.EqualTo(MhcflurryAffinityPredictor.PseudosequenceLength),
                    $"{allele}: every 2020-release pseudosequence is 37 residues (S4 point 1).");
            }
        });
    }

    // M20 — malformed allele tables. A 39-residue row belongs to the 2.3.0 release (S5 point 1) and a 36-residue row
    // to nothing at all; a duplicate allele makes the pseudosequence lookup ambiguous; a header other than
    // allele,sequence is not this file; residues outside the MHCflurry alphabet ACDEFGHIKLMNPQRSTVWYX cannot be
    // BLOSUM62-encoded.
    [Test]
    public void ReadAlleleSequences_MalformedTables_ThrowInvalidData()
    {
        string thirtySix = MhcflurryPackTestData.A0201[..36];
        // The 2.3.0 pseudosequence of HLA-A*01:01 (S5 point 1), 39 residues.
        string thirtyNine = "YFGERAMPYQENMAHTDANTLYGIIYRDYTWVARVYRGY";

        Assert.Multiple(() =>
        {
            Assert.That(thirtyNine, Has.Length.EqualTo(39), "The 2.3.0 pseudosequence of HLA-A*01:01 is 39 residues.");
            Assert.Throws<InvalidDataException>(
                () => ReadSequences($"{Header}\nHLA-A*02:01,{thirtySix}\n"),
                "A 36-residue pseudosequence does not match the 37-residue release (S4 point 1).");
            Assert.Throws<InvalidDataException>(
                () => ReadSequences($"{Header}\nHLA-A*01:01,{thirtyNine}\n"),
                "A 39-residue pseudosequence is the 2.3.0 table, not a valid 2020 row (S5 point 1).");
            Assert.Throws<InvalidDataException>(
                () => ReadSequences(
                    $"{Header}\nHLA-A*02:01,{MhcflurryPackTestData.A0201}\nHLA-A*02:01,{MhcflurryPackTestData.B0702}\n"),
                "A duplicate allele would make the pseudosequence lookup ambiguous.");
            Assert.Throws<InvalidDataException>(
                () => ReadSequences($"allele,pseudosequence\nHLA-A*02:01,{MhcflurryPackTestData.A0201}\n"),
                "The header must be exactly allele,sequence (S2 point 2).");
            Assert.Throws<InvalidDataException>(
                () => ReadSequences($"{Header}\nHLA-A*02:01,{MhcflurryPackTestData.A0201[..36]}B\n"),
                "'B' is outside the MHCflurry amino-acid alphabet ACDEFGHIKLMNPQRSTVWYX.");
            Assert.Throws<InvalidDataException>(() => ReadSequences($"{Header}\n"),
                "A header-only table carries no allele.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadAlleleSequences(null!),
                "A null reader is an argument error.");
        });
    }

    #endregion

    #region NormalizeAlleleName(string)

    // M21 — every raw name of the oracle corpus, compared against mhcflurry's own normalize_allele_name with
    // use_allele_aliases=False (ASM-4: HLA-C*01:01 stays HLA-C*01:01 and HLA-B*44:01 stays HLA-B*44:01, because the
    // pseudosequence lookup is keyed on the weights' allele_sequences.csv), restricted to HLA class I (ASM-3: the
    // mouse name H-2-Kb, which mhcgnomes renders as H2-K*b, returns null here).
    [Test]
    public void NormalizeAlleleName_OracleCorpus_MatchesMhcflurryWithoutAliases()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.NamesOracle, "allele_name");

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(30), "The oracle normalises 30 raw allele names.");
            foreach (JsonElement row in rows)
            {
                string raw = row.GetProperty("raw").GetString()!;
                string? expected = Expected(row);

                string? actual = MhcflurryWeightPack.NormalizeAlleleName(raw);

                Assert.That(actual, Is.EqualTo(expected),
                    $"'{raw}' must normalise to {(expected is null ? "null" : "'" + expected + "'")} "
                        + "(oracle normalized_no_alias, ASM-3/ASM-4).");
            }
        });
    }

    // M21 — the named cases of the TestSpec, spelled out so a regression names itself: the ten spellings of
    // HLA-A*02:01 (U2 addendum 4), the Cw forms, the two-field truncation of three- and four-field names, and the
    // unparsable ones.
    [TestCase("HLA-A*02:01", "HLA-A*02:01")]
    [TestCase("HLA-A0201", "HLA-A*02:01")]
    [TestCase("HLA-A*0201", "HLA-A*02:01")]
    [TestCase("A*02:01", "HLA-A*02:01")]
    [TestCase("A0201", "HLA-A*02:01")]
    [TestCase("a*02:01", "HLA-A*02:01")]
    [TestCase("HLA-A*02:01:01", "HLA-A*02:01")]
    [TestCase("HLA-A*02:01:01:01", "HLA-A*02:01")]
    [TestCase("  HLA-A*02:01 ", "HLA-A*02:01")]
    [TestCase("HLA-A*02:01 ", "HLA-A*02:01")]
    [TestCase("B0702", "HLA-B*07:02")]
    [TestCase("HLA-Cw0702", "HLA-C*07:02")]
    [TestCase("Cw*0702", "HLA-C*07:02")]
    [TestCase("HLA-C*01:01", "HLA-C*01:01")]   // ASM-4: the IMGT alias C*01:02 is NOT applied
    [TestCase("HLA-B*44:01", "HLA-B*44:01")]   // ASM-4: the IMGT alias B*44:02 is NOT applied
    [TestCase("HLA-A*02", "HLA-A*02")]
    [TestCase("HLA-E*01:01", "HLA-E*01:01")]
    [TestCase("HLA-G*01:01", "HLA-G*01:01")]
    [TestCase("HLA-B*57:01", "HLA-B*57:01")]
    [TestCase("HLA-A*24:02", "HLA-A*24:02")]
    [TestCase("HLA-A*68:01", "HLA-A*68:01")]
    [TestCase("HLA-A*99:99", "HLA-A*99:99")]   // syntax only: no catalogue membership check
    [TestCase("HLA-A2", null)]
    [TestCase("HLA-A*02:01N", null)]
    [TestCase("HLA-DRB1*01:01", null)]
    [TestCase("H-2-Kb", null)]                 // ASM-3: non-HLA is out of scope
    [TestCase("foo", null)]
    [TestCase("", null)]
    public void NormalizeAlleleName_NamedCases_MatchTheOracleColumn(string raw, string? expected)
    {
        Assert.That(MhcflurryWeightPack.NormalizeAlleleName(raw), Is.EqualTo(expected),
            $"'{raw}' -> {(expected is null ? "null" : "'" + expected + "'")} (oracle normalized_no_alias).");
    }

    // INV-8 — normalisation is idempotent: every non-null output is a fixed point, so normalising a normalised name
    // changes nothing (the oracle outputs are exactly the canonical spellings).
    [Test]
    public void NormalizeAlleleName_IsIdempotentOnEveryNonNullOutput()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.NamesOracle, "allele_name");

        Assert.Multiple(() =>
        {
            foreach (JsonElement row in rows)
            {
                string? once = MhcflurryWeightPack.NormalizeAlleleName(row.GetProperty("raw").GetString()!);
                if (once is null) { continue; }
                Assert.That(MhcflurryWeightPack.NormalizeAlleleName(once), Is.EqualTo(once),
                    $"INV-8: N(N('{once}')) must equal N('{once}').");
            }
        });
    }

    // M21 — a null raw name is an argument error (the method returns null only for names it cannot parse).
    [Test]
    public void NormalizeAlleleName_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.NormalizeAlleleName(null!),
            "A null allele name is an argument error, not an unparsable name.");
    }

    #endregion

    #region TryNormalizePeptide(string, out string)

    // M22 / INV-9 — the predictor's own input contract: upper-case, then length 5..15 and ^[ACDEFGHIKLMNPQRSTVWY]+$
    // (S2 point 9). Lowercase is ACCEPTED because predict_to_dataframe upper-cases first (U2 addendum 2, which
    // supersedes the Evidence recommendation M13); X, '*' and lengths 4/16 are rejected (the oracle returns NaN).
    [Test]
    public void TryNormalizePeptide_OraclePeptideCases_MatchTheReferenceContract()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "peptide_valid");

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(9), "The oracle records nine peptide-validity cases.");
            foreach (JsonElement row in rows)
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                bool expected = row.GetProperty("valid").GetBoolean();

                bool actual = MhcflurryWeightPack.TryNormalizePeptide(peptide, out string normalized);

                Assert.That(actual, Is.EqualTo(expected),
                    $"'{peptide}' must be {(expected ? "accepted" : "rejected")} (oracle 'peptide_valid').");
                if (expected)
                {
                    Assert.That(normalized, Is.EqualTo(peptide.ToUpperInvariant()),
                        $"'{peptide}' must be normalised by upper-casing only (S2 point 9).");
                    Assert.That(normalized, Has.Length.InRange(
                            MhcflurryAffinityPredictor.PeptideMinLength, MhcflurryAffinityPredictor.PeptideMaxLength),
                        $"'{peptide}': the pan models support lengths 5..15 (S2 point 9).");
                }
            }
        });
    }

    // M22 / INV-9 — parity with the reference run on the real models: the rows where the oracle returned NaN are
    // exactly the peptides the contract must reject, and 'siinfekl' (which the oracle scored, IC50 11927.158941)
    // must be accepted and upper-cased.
    [Test]
    public void TryNormalizePeptide_RealOracleInvalidRows_AgreeWithTheNaNPattern()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "affinity_invalid");

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(5), "The real oracle probed five borderline peptides.");
            foreach (JsonElement row in rows)
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                bool scored = row.GetProperty("ic50").ValueKind != JsonValueKind.Null;

                Assert.That(MhcflurryWeightPack.TryNormalizePeptide(peptide, out string normalized),
                    Is.EqualTo(scored),
                    $"'{peptide}': the reference {(scored ? "scored" : "returned NaN for")} it (Stage A A11).");
                if (scored)
                {
                    Assert.That(normalized, Is.EqualTo(peptide.ToUpperInvariant()),
                        $"'{peptide}' is accepted after upper-casing (U2 addendum 2).");
                }
            }
        });
    }

    // M22 — the explicit boundary table of the TestSpec, including the deliberate difference from the lenient
    // MhcflurryAffinityPredictor.EncodePeptide, which maps unknown residues to X (Stage A A11).
    [TestCase("ACDE", false, "")]
    [TestCase("ACDEF", true, "ACDEF")]
    [TestCase("ACDEFGHIKLMNPQR", true, "ACDEFGHIKLMNPQR")]
    [TestCase("ACDEFGHIKLMNPQRS", false, "")]
    [TestCase("SIINFEKLX", false, "")]
    [TestCase("SIINFEKL*", false, "")]
    [TestCase("", false, "")]
    [TestCase("SIIN", false, "")]
    [TestCase("siinfekl", true, "SIINFEKL")]
    public void TryNormalizePeptide_BoundaryTable_MatchesTheSpecifiedContract(
        string peptide, bool valid, string expected)
    {
        bool actual = MhcflurryWeightPack.TryNormalizePeptide(peptide, out string normalized);

        Assert.Multiple(() =>
        {
            Assert.That(actual, Is.EqualTo(valid),
                $"'{peptide}': length 5..15 and [ACDEFGHIKLMNPQRSTVWY]+ after upper-casing (S2 point 9).");
            if (valid)
            {
                Assert.That(normalized, Is.EqualTo(expected), $"'{peptide}' normalises to '{expected}'.");
            }
        });
    }

    // M22 — a null peptide is an argument error (false is reserved for peptides the predictor would reject).
    [Test]
    public void TryNormalizePeptide_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.TryNormalizePeptide(null!, out _),
            "A null peptide is an argument error.");
    }

    #endregion
}
