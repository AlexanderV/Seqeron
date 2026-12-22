using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-SEED-001: Seed Sequence Analysis
/// Canonical test file for GetSeedSequence, CreateMiRna, CompareSeedRegions.
/// Evidence: miRBase, TargetScan, Bartel (2009), Lewis (2005).
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_SeedAnalysis_Tests
{
    #region Reference Data (miRBase)

    // hsa-let-7a-5p: UGAGGUAGUAGGUUGUAUAGUU → seed GAGGUAG
    private const string Let7a_Sequence = "UGAGGUAGUAGGUUGUAUAGUU";
    private const string Let7a_Seed = "GAGGUAG";

    // hsa-let-7b-5p: UGAGGUAGUAGGUUGUGUGGUU → seed GAGGUAG
    private const string Let7b_Sequence = "UGAGGUAGUAGGUUGUGUGGUU";
    private const string Let7b_Seed = "GAGGUAG";

    // hsa-let-7c-5p: UGAGGUAGUAGGUUGUAUGGUU → seed GAGGUAG
    private const string Let7c_Sequence = "UGAGGUAGUAGGUUGUAUGGUU";
    private const string Let7c_Seed = "GAGGUAG";

    // hsa-miR-21-5p: UAGCUUAUCAGACUGAUGUUGA → seed AGCUUAU
    private const string MiR21_Sequence = "UAGCUUAUCAGACUGAUGUUGA";

    #endregion

    #region ASCII-only case folding (SequenceCase.ToUpperAscii)

    [Test]
    public void GetSeedSequence_NonAsciiLetters_AreNotFoldedToAscii()
    {
        // U+017F (long s) and U+0131 (dotless i) upper-case to 'S' / 'I' under ToUpperInvariant;
        // the canonical ASCII-only fold must leave them untouched (T is kept: DNA alphabet preserved).
        Assert.That(GetSeedSequence("U\u017F\u0131gauaaAA"), Is.EqualTo("\u017F\u0131GAUAA"));
        Assert.That(GetSeedSequence("utgaggtagtt"), Is.EqualTo("TGAGGTA"));
    }

    [Test]
    public void FindTargetScanSiteGroups_NonAsciiLetters_AreNotFoldedToAscii()
    {
        // 8mer site for GAGGUAG: reverse complement CUACCUC + A (the first 14 nucleotide letters are masked by readUTRs, hence the prefix). Non-ASCII letters in the UTR must not become ASCII letters.
        var withNonAscii = new Dictionary<string, string> { ["hsa"] = "ACGUACGUACGUACG\u017FNN\u0131NNCUACCUCANNN" };
        var withN = new Dictionary<string, string> { ["hsa"] = "ACGUACGUACGUACGNNNNNNCUACCUCANNN" };
        var a = FindTargetScanSiteGroups("GAGGUAG", withNonAscii);
        var b = FindTargetScanSiteGroups("GAGGUAG", withN);
        Assert.That(a, Is.Not.Empty);
        Assert.That(a.SelectMany(g => g.Sites).Select(x => (x.MsaStart, x.MsaEnd)),
            Is.EqualTo(b.SelectMany(g => g.Sites).Select(x => (x.MsaStart, x.MsaEnd))));
    }

    #endregion

    #region M-001: GetSeedSequence — Known miRNA returns correct seed

    [Test]
    public void GetSeedSequence_Let7a_ReturnsGAGGUAG()
    {
        // Evidence: miRBase hsa-let-7a-5p, seed = positions 2-8
        string seed = GetSeedSequence(Let7a_Sequence);

        Assert.That(seed, Is.EqualTo(Let7a_Seed));
    }

    #endregion

    #region M-002: GetSeedSequence — Multiple known miRNAs

    [TestCase("UAGCUUAUCAGACUGAUGUUGA", "AGCUUAU", TestName = "miR-21")]
    [TestCase("UUAAUGCUAAUUGUGAUAGGGGU", "UAAUGCU", TestName = "miR-155")]
    [TestCase("UGGAAUGUAAAGAAGUAUGUAU", "GGAAUGU", TestName = "miR-1")]
    public void GetSeedSequence_KnownMiRNAs_ReturnsExpectedSeed(string sequence, string expectedSeed)
    {
        // Evidence: miRBase reference sequences
        string seed = GetSeedSequence(sequence);

        Assert.That(seed, Is.EqualTo(expectedSeed));
    }

    #endregion

    #region M-003: GetSeedSequence — Seed is always 7 nucleotides

    [TestCase("UGAGGUAGUAGGUUGUAUAGUU", TestName = "let-7a (22 nt)")]
    [TestCase("UAGCUUAUCAGACUGAUGUUGA", TestName = "miR-21 (22 nt)")]
    [TestCase("UUAAUGCUAAUUGUGAUAGGGGU", TestName = "miR-155 (23 nt)")]
    [TestCase("ABCDEFGH", TestName = "minimum 8 nt")]
    [TestCase("ABCDEFGHIJKLMNOP", TestName = "16 nt")]
    public void GetSeedSequence_ValidInput_ReturnsExactly7Characters(string sequence)
    {
        // Evidence: TargetScan: seed region is always 7 nt (positions 2-8)
        string seed = GetSeedSequence(sequence);

        Assert.That(seed, Has.Length.EqualTo(7));
    }

    #endregion

    #region M-004: GetSeedSequence — Empty/null input returns empty

    [Test]
    public void GetSeedSequence_NullInput_ReturnsEmpty()
    {
        Assert.That(GetSeedSequence(null!), Is.Empty);
    }

    [Test]
    public void GetSeedSequence_EmptyString_ReturnsEmpty()
    {
        Assert.That(GetSeedSequence(""), Is.Empty);
    }

    #endregion

    #region M-005: GetSeedSequence — Short sequence (< 8 nt) returns empty

    [TestCase("U", TestName = "1 nt")]
    [TestCase("UA", TestName = "2 nt")]
    [TestCase("UAGCA", TestName = "5 nt")]
    [TestCase("UAGCAUU", TestName = "7 nt")]
    public void GetSeedSequence_ShortSequence_ReturnsEmpty(string sequence)
    {
        // Evidence: Cannot extract 7-nt seed from sequence shorter than 8 nt
        string seed = GetSeedSequence(sequence);

        Assert.That(seed, Is.Empty);
    }

    #endregion

    #region M-006: GetSeedSequence — Case normalization

    [Test]
    public void GetSeedSequence_LowercaseInput_ReturnsUppercaseSeed()
    {
        // Evidence: Implementation normalizes to uppercase
        string seed = GetSeedSequence("ugagguaguagguuguauaguu");

        Assert.That(seed, Is.EqualTo("GAGGUAG"));
    }

    [Test]
    public void GetSeedSequence_MixedCaseInput_ReturnsUppercaseSeed()
    {
        string seed = GetSeedSequence("uGaGgUaGuAgGuUgUaUaGuu");

        Assert.That(seed, Is.EqualTo("GAGGUAG"));
    }

    #endregion

    #region M-007: CreateMiRna — Factory produces correct record

    [Test]
    public void CreateMiRna_Let7a_ProducesCorrectRecord()
    {
        // Evidence: miRBase hsa-let-7a-5p
        var mirna = CreateMiRna("let-7a", Let7a_Sequence);

        Assert.Multiple(() =>
        {
            Assert.That(mirna.Name, Is.EqualTo("let-7a"));
            Assert.That(mirna.Sequence, Is.EqualTo(Let7a_Sequence));
            Assert.That(mirna.SeedSequence, Is.EqualTo(Let7a_Seed));
            Assert.That(mirna.SeedStart, Is.EqualTo(1));
            Assert.That(mirna.SeedEnd, Is.EqualTo(7));
        });
    }

    #endregion

    #region M-008: CreateMiRna — DNA input converted to RNA

    [Test]
    public void CreateMiRna_DnaInput_ConvertsToRna()
    {
        // Evidence: Standard T→U conversion
        string dnaSequence = "TGAGGTAGTAGGTTGTATAGTT"; // DNA version of let-7a
        var mirna = CreateMiRna("let-7a-dna", dnaSequence);

        Assert.Multiple(() =>
        {
            Assert.That(mirna.Sequence, Does.Not.Contain("T"));
            Assert.That(mirna.Sequence, Does.Contain("U"));
            Assert.That(mirna.Sequence, Is.EqualTo(Let7a_Sequence));
            Assert.That(mirna.SeedSequence, Is.EqualTo(Let7a_Seed));
        });
    }

    #endregion

    #region M-009: CompareSeedRegions — Identical seeds

    [Test]
    public void CompareSeedRegions_IdenticalSeeds_ZeroMismatchesSameFamily()
    {
        // Evidence: TargetScan: same seed = same family
        var mirna1 = CreateMiRna("let-7a", Let7a_Sequence);
        var mirna2 = CreateMiRna("let-7b", Let7b_Sequence);

        var result = CompareSeedRegions(mirna1, mirna2);

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(7));
            Assert.That(result.Mismatches, Is.EqualTo(0));
            Assert.That(result.IsSameFamily, Is.True);
        });
    }

    #endregion

    #region M-010: CompareSeedRegions — Different seeds

    [Test]
    public void CompareSeedRegions_Let7a_Vs_MiR21_CorrectHammingDistance()
    {
        // Evidence: Hamming distance between GAGGUAG and AGCUUAU
        var let7a = CreateMiRna("let-7a", Let7a_Sequence);
        var mir21 = CreateMiRna("miR-21", MiR21_Sequence);

        var result = CompareSeedRegions(let7a, mir21);

        // Manually compute: G≠A, A=A, G≠C, G≠U, U≠U→match? G vs U: G≠U, A≠A→match? A vs A: match, G≠U
        // GAGGUAG vs AGCUUAU:
        // G≠A, A≠G, G≠C, G≠U, U≠U→U=U match, A=A match, G≠U
        // Pos 0: G vs A → mismatch
        // Pos 1: A vs G → mismatch
        // Pos 2: G vs C → mismatch
        // Pos 3: G vs U → mismatch
        // Pos 4: U vs U → match
        // Pos 5: A vs A → match
        // Pos 6: G vs U → mismatch
        // Matches=2, Mismatches=5

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(2));
            Assert.That(result.Mismatches, Is.EqualTo(5));
            Assert.That(result.IsSameFamily, Is.False);
        });
    }

    #endregion

    #region M-011: CompareSeedRegions — Single mismatch

    [Test]
    public void CompareSeedRegions_SingleMismatch_CorrectlyReported()
    {
        // Create two miRNAs that differ in exactly one seed position
        // Seed of "XGAGGUAGUYYY..." = GAGGUAG (let-7a seed)
        // Modify one position: change position 2-8 to GAGUUAG (pos 4: G→U)
        // Build sequences: U + seed + padding
        var mirna1 = CreateMiRna("ref", "UGAGGUAGXXXXXXXXXXXXXXX");
        var mirna2 = CreateMiRna("mut", "UGAGUUAGXXXXXXXXXXXXXXX");

        // mirna1 seed: GAGGUAG
        // mirna2 seed: GAGUUAG
        // Diff at pos 2: G vs U → 1 mismatch, 6 matches

        var result = CompareSeedRegions(mirna1, mirna2);

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(6));
            Assert.That(result.Mismatches, Is.EqualTo(1));
            Assert.That(result.IsSameFamily, Is.False);
        });
    }

    #endregion

    #region M-012: CompareSeedRegions — Empty seed handling

    [Test]
    public void CompareSeedRegions_EmptySeed_ReturnsGracefulResult()
    {
        // Evidence: Bartel (2009): miRNAs are ~23 nt; <8 nt is invalid input — defensive guard
        var validMirna = CreateMiRna("let-7a", Let7a_Sequence);
        var shortMirna = CreateMiRna("short", "UAGCA"); // Too short → empty seed

        var result = CompareSeedRegions(validMirna, shortMirna);

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(0));
            Assert.That(result.Mismatches, Is.EqualTo(0));
            Assert.That(result.IsSameFamily, Is.False);
        });
    }

    [Test]
    public void CompareSeedRegions_BothEmptySeeds_ReturnsGracefulResult()
    {
        var short1 = CreateMiRna("s1", "UGA");
        var short2 = CreateMiRna("s2", "UAG");

        var result = CompareSeedRegions(short1, short2);

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(0));
            Assert.That(result.Mismatches, Is.EqualTo(0));
            Assert.That(result.IsSameFamily, Is.False);
        });
    }

    #endregion

    #region S-001: GetSeedSequence — Boundary (exactly 8 nt)

    [Test]
    public void GetSeedSequence_Exactly8Nucleotides_ReturnsSeed()
    {
        // Evidence: Minimum viable input for seed extraction
        string seed = GetSeedSequence("ABCDEFGH");

        Assert.That(seed, Is.EqualTo("BCDEFGH"));
    }

    #endregion

    #region S-002: CreateMiRna — Mixed case DNA input

    [Test]
    public void CreateMiRna_MixedCaseDna_ConvertsCorrectly()
    {
        // Evidence: Robustness requirement
        string mixedDna = "tGaGgTaGtAgGtTgTaTaGtT";
        var mirna = CreateMiRna("mixed", mixedDna);

        Assert.Multiple(() =>
        {
            Assert.That(mirna.Sequence, Is.EqualTo(Let7a_Sequence));
            Assert.That(mirna.SeedSequence, Is.EqualTo(Let7a_Seed));
        });
    }

    #endregion

    #region S-003: let-7 family members share identical seed

    [Test]
    public void GetSeedSequence_Let7Family_AllShareSameSeed()
    {
        // Evidence: miRBase let-7a/b/c all have seed GAGGUAG
        string seedA = GetSeedSequence(Let7a_Sequence);
        string seedB = GetSeedSequence(Let7b_Sequence);
        string seedC = GetSeedSequence(Let7c_Sequence);

        Assert.Multiple(() =>
        {
            Assert.That(seedA, Is.EqualTo(Let7a_Seed));
            Assert.That(seedB, Is.EqualTo(Let7b_Seed));
            Assert.That(seedC, Is.EqualTo(Let7c_Seed));
            Assert.That(seedA, Is.EqualTo(seedB));
            Assert.That(seedB, Is.EqualTo(seedC));
        });
    }

    #endregion

    #region S-004: CompareSeedRegions — Completely different seeds

    [Test]
    public void CompareSeedRegions_CompletelyDifferentSeeds_MaxMismatches()
    {
        // Evidence: Maximal Hamming distance = seed length
        // Construct two miRNAs with maximally different seeds
        // Seed1: AAAAAAA, Seed2: UUUUUUU
        var mirna1 = CreateMiRna("all-A", "UAAAAAAAXXXXXXXXXXX");
        var mirna2 = CreateMiRna("all-U", "UUUUUUUUXXXXXXXXXXX");

        var result = CompareSeedRegions(mirna1, mirna2);

        Assert.Multiple(() =>
        {
            Assert.That(result.Matches, Is.EqualTo(0));
            Assert.That(result.Mismatches, Is.EqualTo(7));
            Assert.That(result.IsSameFamily, Is.False);
        });
    }

    #endregion

    #region C-001: Seed extraction is a pure function (deterministic)

    [Test]
    public void GetSeedSequence_CalledMultipleTimes_ReturnsSameResult()
    {
        // Evidence: Implementation requirement — pure function
        string result1 = GetSeedSequence(Let7a_Sequence);
        string result2 = GetSeedSequence(Let7a_Sequence);
        string result3 = GetSeedSequence(Let7a_Sequence);

        Assert.Multiple(() =>
        {
            Assert.That(result1, Is.EqualTo(Let7a_Seed));
            Assert.That(result2, Is.EqualTo(result1));
            Assert.That(result3, Is.EqualTo(result1));
        });
    }

    #endregion

    #region Review 2026-09 — seed-family operations (GroupBySeedFamily, FindSimilarMiRnas, GenerateSeedVariants)

    // hsa-miR-590-5p (RNAcentral URS00005CACA0): GAGCUUAUUCAUAAAAGUGCAG
    // nt 2-8 = AGCUUAU = miR-21-5p seed ⇒ same TargetScan family (miR-21-5p/590-5p).
    private const string MiR590_5p_Sequence = "GAGCUUAUUCAUAAAAGUGCAG";

    [Test]
    public void GroupBySeedFamily_RealFamilies_GroupsByNt2To8()
    {
        // Bartel (2009): family = same sequence at nt 2-8; TargetScan miR_Family_Info "Seed+m8".
        var mirnas = new[]
        {
            CreateMiRna("let-7a", Let7a_Sequence),
            CreateMiRna("let-7b", Let7b_Sequence),
            CreateMiRna("let-7c", Let7c_Sequence),
            CreateMiRna("miR-21-5p", MiR21_Sequence),
            CreateMiRna("miR-590-5p", MiR590_5p_Sequence),
        };

        var families = GroupBySeedFamily(mirnas).ToDictionary(f => f.SeedFamily, f => f.Members.Select(m => m.Name).ToArray());

        Assert.That(families.Keys, Is.EquivalentTo(new[] { "GAGGUAG", "AGCUUAU" }));
        Assert.That(families["GAGGUAG"], Is.EquivalentTo(new[] { "let-7a", "let-7b", "let-7c" }));
        Assert.That(families["AGCUUAU"], Is.EquivalentTo(new[] { "miR-21-5p", "miR-590-5p" }));
    }

    [Test]
    public void GroupBySeedFamily_SeedlessMiRna_BelongsToNoFamily()
    {
        // A <8-nt sequence has no nt 2-8 seed ⇒ no family (was grouped under an "" family).
        var mirnas = new[] { CreateMiRna("short1", "UGA"), CreateMiRna("short2", "UAG"), CreateMiRna("let-7a", Let7a_Sequence) };

        var families = GroupBySeedFamily(mirnas).ToList();

        Assert.That(families, Has.Count.EqualTo(1));
        Assert.That(families[0].SeedFamily, Is.EqualTo("GAGGUAG"));
    }

    [Test]
    public void SeedFamily_DnaAndLowercaseSeedEncoding_IsSameFamily()
    {
        // TargetScan targetscan_70.pl normalises seeds with s/T/U/gi; uc() before use,
        // so "gaggtag" and "GAGGUAG" are the same let-7 seed.
        var rna = CreateMiRna("let-7a", Let7a_Sequence);
        var dnaRecord = new MiRna("let-7a-dna", "tgaggtagtaggttgtatagtt", "gaggtag", 1, 7);

        var cmp = CompareSeedRegions(rna, dnaRecord);
        var families = GroupBySeedFamily(new[] { rna, dnaRecord }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(cmp.Matches, Is.EqualTo(7));
            Assert.That(cmp.Mismatches, Is.EqualTo(0));
            Assert.That(cmp.IsSameFamily, Is.True);
            Assert.That(families, Has.Count.EqualTo(1));
            Assert.That(families[0].SeedFamily, Is.EqualTo("GAGGUAG"));
        });
    }

    [Test]
    public void FindSimilarMiRnas_RealSeeds_UsesSeedHammingDistance()
    {
        // miR-590-5p seed AGCUUAU = miR-21 seed (0 mm); let-7a GAGGUAG vs AGCUUAU = 5 mm (M-010).
        var query = CreateMiRna("miR-21-5p", MiR21_Sequence);
        var db = new[] { CreateMiRna("miR-590-5p", MiR590_5p_Sequence), CreateMiRna("let-7a", Let7a_Sequence) };

        Assert.That(FindSimilarMiRnas(query, db, 0).Select(m => m.Name), Is.EqualTo(new[] { "miR-590-5p" }));
        Assert.That(FindSimilarMiRnas(query, db, 4).Select(m => m.Name), Is.EqualTo(new[] { "miR-590-5p" }));
        Assert.That(FindSimilarMiRnas(query, db, 5).Select(m => m.Name), Is.EqualTo(new[] { "miR-590-5p", "let-7a" }));
    }

    [Test]
    public void FindSimilarMiRnas_SeedlessEntries_NeverSimilar()
    {
        // Defect repro (pre-fix): an entry with an empty seed scored 0 mismatches (loop over
        // min length = 0) and was returned as an exact seed match to any query; an empty query
        // seed matched the whole database.
        var let7a = CreateMiRna("let-7a", Let7a_Sequence);
        var shortEntry = CreateMiRna("short", "UGA");

        Assert.That(FindSimilarMiRnas(let7a, new[] { shortEntry }, 0), Is.Empty);
        Assert.That(FindSimilarMiRnas(shortEntry, new[] { let7a }, 0), Is.Empty);
    }

    [Test]
    public void GenerateSeedVariants_LowercaseDnaSeed_NormalisedWithoutDuplicates()
    {
        // 1 + 3·7 = 22 distinct sequences for a 7-nt seed; T→U / upper-case as in TargetScan.
        var variants = GenerateSeedVariants("gaggtag").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(variants, Has.Count.EqualTo(22));
            Assert.That(variants.Distinct().Count(), Is.EqualTo(22));
            Assert.That(variants[0], Is.EqualTo("GAGGUAG"));
            Assert.That(variants.All(v => v.All(c => "ACGU".Contains(c))), Is.True);
        });
    }

    [Test]
    public void GenerateSeedVariants_SevenNtSeed_Yields22_AndHasOnlyTheSingleArgumentOverload()
    {
        Assert.That(GenerateSeedVariants("GAGGUAG").ToList(), Has.Count.EqualTo(22));
        // R2-A3: the dead (string, bool includeWobble) overload was removed.
        var overloads = typeof(Seqeron.Genomics.Annotation.MiRnaAnalyzer).GetMethods()
            .Where(m => m.Name == nameof(GenerateSeedVariants)).ToList();
        Assert.That(overloads, Has.Count.EqualTo(1));
        Assert.That(overloads[0].GetParameters(), Has.Length.EqualTo(1));
    }

    [Test]
    public void NullInputs_ThrowArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(() => CreateMiRna("x", null!));
        Assert.Throws<ArgumentNullException>(() => GenerateSeedVariants(null!));
        Assert.Throws<ArgumentNullException>(() => GroupBySeedFamily(null!));
        Assert.Throws<ArgumentNullException>(() => FindSimilarMiRnas(CreateMiRna("a", Let7a_Sequence), null!));
    }

    [Test]
    public void CalculateGcFraction_DelegatesToCanonicalGcFraction()
    {
        // let-7a UGAGGUAGUAGGUUGUAUAGUU: G+C = 8 of 22 nt; Biopython gc_fraction = 0.36363636...
        Assert.That(CalculateGcFraction(Let7a_Sequence), Is.EqualTo(8.0 / 22).Within(1e-12));
        Assert.That(CalculateGcFraction(Let7a_Sequence), Is.EqualTo(Let7a_Sequence.CalculateGcFractionFast()));
        Assert.That(CalculateGcFraction("GCNN"), Is.EqualTo(1.0)); // N excluded from denominator (Biopython "remove")
    }

    #endregion
}
