// MRNA-LINKER-001 — Epitope linker library and polyepitope junction assembly
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-LINKER-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-LINKER-001.md
// Oracle:   tools/review/oracles/B32/mrna_linker_oracle.py (independent of the C# code; run 2026-12-23)
// Source: Schubert B, Kohlbacher O (2016). Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
//         pVACtools/pVACvector (Hundal et al.) run_argument_parser.py --spacers default, docs/pvacvector/run.rst
//                 https://github.com/griffithlab/pVACtools
//         Chen X, Zaro JL, Shen WC (2013). Adv Drug Deliv Rev 65:1357. https://doi.org/10.1016/j.addr.2012.09.039
//         Aguilar-Gurrieri C et al. (2023). Cancer Immunol Immunother. https://doi.org/10.1007/s00262-023-03409-3

using Seqeron.Genomics.MolTools;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaLinkerLibrary_Tests
{
    // Schubert & Kohlbacher 2016 Fig. 2 design: KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV.
    private static readonly string[] SchubertEpitopes = { "KLLEEVLLL", "ALADGVQKV", "SVASTTTGV" };
    private static readonly string[] SchubertLinkers = { "HDH", "HH" };

    private const string StandardTwenty = "ACDEFGHIKLMNPQRSTVWY";

    private static readonly (string Sequence, LinkerClass Class, string SourceHint)[] ExpectedCatalogue =
    {
        ("GGS", LinkerClass.Flexible, "pVACvector default list"),
        ("GGGS", LinkerClass.Flexible, "Aguilar-Gurrieri 2023"),
        ("GGGGS", LinkerClass.Flexible, "Chen 2013"),
        ("EAAAK", LinkerClass.Rigid, "Chen 2013"),
        ("AAY", LinkerClass.CleavageDirecting, "Schubert 2016; pVACvector"),
        ("AAA", LinkerClass.CleavageDirecting, "Aguilar-Gurrieri 2023"),
        ("AAL", LinkerClass.CleavageDirecting, "Aguilar-Gurrieri 2023; pVACvector"),
        ("ADL", LinkerClass.CleavageDirecting, "Aguilar-Gurrieri 2023"),
        ("A", LinkerClass.CleavageDirecting, "Aguilar-Gurrieri 2023"),
        ("ALL", LinkerClass.CleavageDirecting, "Schubert 2016"),
        ("SSL", LinkerClass.CleavageDirecting, "Schubert 2016"),
        ("GPGPG", LinkerClass.HelperEpitopeSpacer, "pVACvector; Invencao 2021"),
        ("HH", LinkerClass.DesignedSpacer, "Schubert 2016 Fig. 2"),
        ("HDH", LinkerClass.DesignedSpacer, "Schubert 2016 Fig. 2"),
        ("HHHH", LinkerClass.Candidate, "pVACvector default list"),
        ("HHAA", LinkerClass.Candidate, "pVACvector default list"),
        ("HHC", LinkerClass.Candidate, "pVACvector default list"),
        ("HHH", LinkerClass.Candidate, "pVACvector default list"),
        ("HHHD", LinkerClass.Candidate, "pVACvector default list"),
        ("HHL", LinkerClass.Candidate, "pVACvector default list"),
        ("HHHC", LinkerClass.Candidate, "pVACvector default list"),
    };

    // Oracle output (mrna_linker_oracle.py, schubert_fig2.junction_kmers_first_junction), (start, peptide).
    private static readonly (int Start, string Peptide)[] OracleK8 =
    {
        (2, "LEEVLLLH"), (3, "EEVLLLHD"), (4, "EVLLLHDH"), (5, "VLLLHDHA"), (6, "LLLHDHAL"),
        (7, "LLHDHALA"), (8, "LHDHALAD"), (9, "HDHALADG"), (10, "DHALADGV"), (11, "HALADGVQ"),
    };

    private static readonly (int Start, string Peptide)[] OracleK9 =
    {
        (1, "LLEEVLLLH"), (2, "LEEVLLLHD"), (3, "EEVLLLHDH"), (4, "EVLLLHDHA"), (5, "VLLLHDHAL"),
        (6, "LLLHDHALA"), (7, "LLHDHALAD"), (8, "LHDHALADG"), (9, "HDHALADGV"), (10, "DHALADGVQ"),
        (11, "HALADGVQK"),
    };

    private static readonly (int Start, string Peptide)[] OracleK10 =
    {
        (0, "KLLEEVLLLH"), (1, "LLEEVLLLHD"), (2, "LEEVLLLHDH"), (3, "EEVLLLHDHA"), (4, "EVLLLHDHAL"),
        (5, "VLLLHDHALA"), (6, "LLLHDHALAD"), (7, "LLHDHALADG"), (8, "LHDHALADGV"), (9, "HDHALADGVQ"),
        (10, "DHALADGVQK"), (11, "HALADGVQKV"),
    };

    private static readonly (int Start, string Peptide)[] OracleK11 =
    {
        (0, "KLLEEVLLLHD"), (1, "LLEEVLLLHDH"), (2, "LEEVLLLHDHA"), (3, "EEVLLLHDHAL"), (4, "EVLLLHDHALA"),
        (5, "VLLLHDHALAD"), (6, "LLLHDHALADG"), (7, "LLHDHALADGV"), (8, "LHDHALADGVQ"), (9, "HDHALADGVQK"),
        (10, "DHALADGVQKV"),
    };

    private static (int Start, string Peptide)[] Project(IReadOnlyList<(int Start, int Length, string Peptide)> kmers) =>
        kmers.Select(x => (x.Start, x.Peptide)).ToArray();

    #region Catalogue / Find / GetByClass

    // M1 — Catalogue content: 21 entries, sequence and class per Evidence Dataset D.
    [Test]
    public void Catalogue_ContainsExactlyTheSourcedEntriesWithTheirClasses()
    {
        var catalogue = MrnaLinkerLibrary.Catalogue;

        Assert.That(catalogue, Has.Count.EqualTo(21),
            "Evidence Dataset D: 3 Flexible + 1 Rigid + 7 CleavageDirecting + 1 Helper + 2 Designed + 7 Candidate = 21");
        Assert.That(catalogue.Select(e => e.Sequence).Distinct().Count(), Is.EqualTo(21),
            "Evidence Dataset D: each sequence appears once (AAL only as CleavageDirecting)");

        foreach (var (sequence, linkerClass, hint) in ExpectedCatalogue)
        {
            var entry = catalogue.SingleOrDefault(e => e.Sequence == sequence);
            Assert.That(entry, Is.Not.Null, $"Evidence Dataset D lists {sequence} ({hint})");
            Assert.That(entry!.Class, Is.EqualTo(linkerClass), $"Evidence Dataset D class of {sequence} ({hint})");
        }
    }

    // M2 — Sourced only: every entry carries a source; KK and HEYGAGVV are BLOCKED (no opened source) and absent.
    [Test]
    public void Catalogue_EveryEntryHasSource_AndBlockedSequencesAreAbsent()
    {
        foreach (var entry in MrnaLinkerLibrary.Catalogue)
        {
            Assert.That(entry.Source, Is.Not.Null.And.Not.Empty,
                $"INV-5 (Evidence Dataset D): {entry.Sequence} must carry the citation of an opened source");
            Assert.That(entry.Sequence, Is.Not.Empty.And.Matches("^[ACDEFGHIKLMNPQRSTVWY]+$"),
                "INV-5 / Evidence Assumption 4: upper-case standard-20 residues only");
        }

        Assert.That(MrnaLinkerLibrary.Find("KK"), Is.Null,
            "INV-6: KK has no opened source (Evidence 'could not be opened', BLOCKED)");
        Assert.That(MrnaLinkerLibrary.Find("HEYGAGVV"), Is.Null,
            "INV-6: HEYGAGVV has no opened source (Evidence 'could not be opened', BLOCKED)");
    }

    // S1 — Find is case-insensitive; unknown returns null (Dataset D).
    [Test]
    public void Find_IsCaseInsensitive_AndUnknownReturnsNull()
    {
        var lower = MrnaLinkerLibrary.Find("aay");

        Assert.That(lower, Is.Not.Null, "Evidence Dataset D lists AAY; lookup is case-insensitive");
        Assert.That(lower!.Sequence, Is.EqualTo("AAY"), "stored sequence is upper-case (Evidence Assumption 4)");
        Assert.That(lower.Class, Is.EqualTo(LinkerClass.CleavageDirecting),
            "AAY is proteasomal cleavage-directing (Schubert 2016; pVACvector; Brinkman 2007)");
        Assert.That(MrnaLinkerLibrary.Find("ZZZ"), Is.Null, "ZZZ is not in Evidence Dataset D");
    }

    // S2 — GetByClass exact sets (Dataset D).
    [Test]
    public void GetByClass_ReturnsExactSetsOfDatasetD()
    {
        Assert.That(MrnaLinkerLibrary.GetByClass(LinkerClass.Flexible).Select(e => e.Sequence),
            Is.EquivalentTo(new[] { "GGS", "GGGS", "GGGGS" }), "Dataset D: Flexible (Chen 2013; pVACvector; Aguilar-Gurrieri 2023)");
        Assert.That(MrnaLinkerLibrary.GetByClass(LinkerClass.Rigid).Select(e => e.Sequence),
            Is.EquivalentTo(new[] { "EAAAK" }), "Dataset D: Rigid (Chen 2013)");
        Assert.That(MrnaLinkerLibrary.GetByClass(LinkerClass.HelperEpitopeSpacer).Select(e => e.Sequence),
            Is.EquivalentTo(new[] { "GPGPG" }), "Dataset D: GPGPG helper-epitope spacer (pVACvector; Invencao 2021)");
    }

    #endregion

    #region PvacvectorDefaultSpacers

    // M3 — pVACvector default spacer list, in order, "None" first (oracle parsed from run_argument_parser.py).
    [Test]
    public void PvacvectorDefaultSpacers_EqualsOrderedThirteenEntryList()
    {
        string[] expected = { "None", "AAY", "HHHH", "GGS", "GPGPG", "HHAA", "AAL", "HH", "HHC", "HHH", "HHHD", "HHL", "HHHC" };

        Assert.That(MrnaLinkerLibrary.PvacvectorDefaultSpacers, Is.EqualTo(expected),
            "pVACvector --spacers default (run_argument_parser.py; oracle pvacvector_default_spacers)");
    }

    // S6 — determinism and immutability.
    [Test]
    public void LibraryLists_AreDeterministicAndReadOnly()
    {
        var firstCatalogue = MrnaLinkerLibrary.Catalogue.Select(e => e.Sequence).ToList();
        var firstSpacers = MrnaLinkerLibrary.PvacvectorDefaultSpacers.ToList();
        Assert.That(MrnaLinkerLibrary.Catalogue.Select(e => e.Sequence),
            Is.EqualTo(firstCatalogue), "repeated calls return the same sequence of entries");
        Assert.That(MrnaLinkerLibrary.PvacvectorDefaultSpacers, Is.EqualTo(firstSpacers),
            "repeated calls return the same ordered list");

        var catalogue = (ICollection<EpitopeLinker>)MrnaLinkerLibrary.Catalogue;
        var spacers = (ICollection<string>)MrnaLinkerLibrary.PvacvectorDefaultSpacers;
        Assert.That(catalogue.IsReadOnly, Is.True, "design (TestSpec S6): Catalogue is read-only");
        Assert.That(spacers.IsReadOnly, Is.True, "design (TestSpec S6): PvacvectorDefaultSpacers is read-only");
        Assert.That(() => spacers.Add("XX"), NUnit.Framework.Throws.InstanceOf<NotSupportedException>(), "read-only list rejects mutation");
    }

    #endregion

    #region BuildFlexibleLinker / BuildRigidLinker

    // M8 — (GGGGS)n, Chen 2013; n < 1 throws.
    [TestCase(1, "GGGGS")]
    [TestCase(2, "GGGGSGGGGS")]
    [TestCase(3, "GGGGSGGGGSGGGGS")]
    public void BuildFlexibleLinker_ReturnsGGGGSRepeats(int n, string expected)
    {
        Assert.That(MrnaLinkerLibrary.BuildFlexibleLinker(n), Is.EqualTo(expected),
            "Chen 2013: flexible linker (GGGGS)n (oracle gly_ser)");
    }

    [TestCase(0)]
    [TestCase(-1)]
    public void BuildFlexibleLinker_NonPositiveRepeats_Throws(int n)
    {
        Assert.That(() => MrnaLinkerLibrary.BuildFlexibleLinker(n), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(),
            "TestSpec M8: (GGGGS)n requires n >= 1 (Chen 2013)");
    }

    // M9 — A(EAAAK)nA, n = 2..5 (Arai 2001 via Chen 2013): lengths 12, 17, 22, 27.
    [TestCase(2, "AEAAAKEAAAKA", 12)]
    [TestCase(3, "AEAAAKEAAAKEAAAKA", 17)]
    [TestCase(4, "AEAAAKEAAAKEAAAKEAAAKA", 22)]
    [TestCase(5, "AEAAAKEAAAKEAAAKEAAAKEAAAKA", 27)]
    public void BuildRigidLinker_ReturnsArai_A_EAAAKn_A(int n, string expected, int length)
    {
        string linker = MrnaLinkerLibrary.BuildRigidLinker(n);

        Assert.That(linker, Is.EqualTo(expected), "Chen 2013 / Arai 2001: A(EAAAK)nA (oracle rigid)");
        Assert.That(linker, Has.Length.EqualTo(length), "length = 2 + 5n (hand computation)");
    }

    [TestCase(1)]
    [TestCase(6)]
    [TestCase(0)]
    public void BuildRigidLinker_OutsideTwoToFive_Throws(int n)
    {
        Assert.That(() => MrnaLinkerLibrary.BuildRigidLinker(n), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "Chen 2013 / Arai 2001: the A(EAAAK)nA series is defined for n = 2..5");
    }

    #endregion

    #region Join

    // M4 — Schubert & Kohlbacher 2016 Fig. 2 construct.
    [Test]
    public void Join_SchubertFig2_ReturnsSequenceAndSpans()
    {
        var construct = MrnaLinkerLibrary.Join(SchubertEpitopes, SchubertLinkers);

        Assert.That(construct.Sequence, Is.EqualTo("KLLEEVLLLHDHALADGVQKVHHSVASTTTGV"),
            "Schubert 2016 Fig. 2: KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV (oracle schubert_fig2.sequence)");
        Assert.That(construct.Sequence, Has.Length.EqualTo(32), "oracle schubert_fig2.length");
        Assert.That(construct.EpitopeSpans, Is.EqualTo(new List<(int, int)> { (0, 9), (12, 21), (23, 32) }),
            "oracle epitope_spans (0-based, end-exclusive)");
        Assert.That(construct.LinkerSpans, Is.EqualTo(new List<(int, int)> { (9, 12), (21, 23) }),
            "oracle linker_spans (0-based, end-exclusive)");
    }

    // M5 — no spacers: "None" (pVACvector) and "" (k = 0, Schubert 2016) give the plain concatenation.
    [Test]
    public void Join_NoSpacers_NoneAndEmptyGiveConcatenation()
    {
        const string expected = "KLLEEVLLLALADGVQKVSVASTTTGV";

        var withNone = MrnaLinkerLibrary.Join(SchubertEpitopes, new[] { "None", "None" });
        var withEmpty = MrnaLinkerLibrary.Join(SchubertEpitopes, "");

        Assert.That(withNone.Sequence, Is.EqualTo(expected), "pVACvector 'None' = no spacer (oracle no_linker_join)");
        Assert.That(withNone.Sequence, Has.Length.EqualTo(27), "9+9+9 residues");
        Assert.That(withNone.LinkerSpans.All(s => s.End - s.Start == 0), Is.True,
            "no-spacer junctions have empty linker spans (TestSpec M5)");
        Assert.That(withEmpty.Sequence, Is.EqualTo(expected), "empty uniform linker = no spacer (Schubert 2016, spacer length 0 legal)");
        Assert.That(withEmpty.LinkerSpans.All(s => s.End - s.Start == 0), Is.True, "empty uniform linker gives empty spans");
    }

    // S5 — "none" is case-insensitive.
    [Test]
    public void Join_LowerCaseNone_TreatedAsEmptySpacer()
    {
        var construct = MrnaLinkerLibrary.Join(SchubertEpitopes, new[] { "none", "NONE" });

        Assert.That(construct.Sequence, Is.EqualTo("KLLEEVLLLALADGVQKVSVASTTTGV"),
            "pVACvector spacer 'None' means no spacer; same result as M5");
    }

    // M6 — uniform linker at every junction.
    [Test]
    public void Join_UniformLinker_PutsLinkerAtEveryJunction()
    {
        var construct = MrnaLinkerLibrary.Join(SchubertEpitopes, "AAY");

        Assert.That(construct.Sequence, Is.EqualTo("KLLEEVLLLAAYALADGVQKVAAYSVASTTTGV"),
            "pVACvector assembly: epitope-AAY-epitope-AAY-epitope");
        Assert.That(construct.Sequence, Has.Length.EqualTo(27 + 6), "27 epitope residues + 2 x |AAY| (hand computation)");
        Assert.That(construct.LinkerSpans, Is.EqualTo(new List<(int, int)> { (9, 12), (21, 24) }),
            "linker spans of KLLEEVLLL|AAY|ALADGVQKV|AAY|SVASTTTGV (hand computation)");
    }

    // M7 — N epitopes need N-1 linkers (INV-3, Schubert 2016).
    [Test]
    public void Join_WrongLinkerCount_Throws()
    {
        Assert.That(() => MrnaLinkerLibrary.Join(SchubertEpitopes, new[] { "HDH" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "INV-3: 3 epitopes need 2 linkers (1 given)");
        Assert.That(() => MrnaLinkerLibrary.Join(SchubertEpitopes, new[] { "HDH", "HH", "AAY" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "INV-3: 3 epitopes need 2 linkers (3 given)");
    }

    [Test]
    public void Join_SingleEpitopeAndNoLinkers_ReturnsTheEpitope()
    {
        var construct = MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL" }, Array.Empty<string>());

        Assert.That(construct.Sequence, Is.EqualTo("KLLEEVLLL"), "N = 1 needs N-1 = 0 linkers (INV-3)");
        Assert.That(construct.EpitopeSpans, Is.EqualTo(new List<(int, int)> { (0, 9) }), "single span [0,9)");
        Assert.That(construct.LinkerSpans, Is.Empty, "no linkers, no linker spans");
    }

    // M12 — input validation (Evidence Assumption 4: upper-case standard-20 alphabet).
    [Test]
    public void Join_InvalidInput_Throws()
    {
        Assert.That(() => MrnaLinkerLibrary.Join(null!, SchubertLinkers), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "null epitope list");
        Assert.That(() => MrnaLinkerLibrary.Join(SchubertEpitopes, (IReadOnlyList<string>)null!), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "null linker list");
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL", null!, "SVASTTTGV" }, SchubertLinkers), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "null epitope");
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL", "", "SVASTTTGV" }, SchubertLinkers), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty epitope");
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "KLX", "ALADGVQKV", "SVASTTTGV" }, SchubertLinkers), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "X is outside ACDEFGHIKLMNPQRSTVWY (Assumption 4)");
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "k l", "ALADGVQKV", "SVASTTTGV" }, SchubertLinkers), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "space is outside the standard-20 alphabet (Assumption 4)");
        Assert.That(() => MrnaLinkerLibrary.Join(SchubertEpitopes, new[] { "HXH", "HH" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "linker residues are validated against the standard-20 alphabet (Assumption 4)");
    }

    [Test]
    public void Join_LowerCaseEpitope_IsAcceptedAndUpperCased()
    {
        var construct = MrnaLinkerLibrary.Join(new[] { "klleevlll", "ALADGVQKV", "SVASTTTGV" }, SchubertLinkers);

        Assert.That(construct.Sequence, Is.EqualTo("KLLEEVLLLHDHALADGVQKVHHSVASTTTGV"),
            "TestSpec M12: lower-case epitope accepted and upper-cased (Assumption 4)");
    }

    #endregion

    #region GetJunctionKmers

    // M10 — Dataset A first junction, k = 9: 11 peptides, starts 1..11 (oracle).
    [Test]
    public void GetJunctionKmers_FirstJunctionK9_ReturnsOracleList()
    {
        var kmers = MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 9);

        Assert.That(kmers, Has.Count.EqualTo(11), "oracle junction_kmer_counts[9] = 11");
        Assert.That(Project(kmers), Is.EqualTo(OracleK9), "oracle junction_kmers_first_junction[9]; LLEEVLLLH ... HALADGVQK");
        Assert.That(kmers.All(x => x.Length == 9 && x.Peptide.Length == 9), Is.True, "Length field equals k");
    }

    // M11 — counts for k = 8..11 (oracle; hand check (21-k+1) minus inside windows) and exact lists.
    [TestCase(8, 10)]
    [TestCase(9, 11)]
    [TestCase(10, 12)]
    [TestCase(11, 11)]
    public void GetJunctionKmers_Counts_MatchOracle(int k, int expected)
    {
        var kmers = MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", k);

        Assert.That(kmers, Has.Count.EqualTo(expected),
            $"oracle junction_kmer_counts[{k}]; hand check: {21 - k + 1} windows minus {2 * Math.Max(0, 10 - k)} inside");
    }

    [Test]
    public void GetJunctionKmers_K8K10K11_MatchOracleLists()
    {
        Assert.That(Project(MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 8)), Is.EqualTo(OracleK8), "oracle k=8");
        Assert.That(Project(MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 10)), Is.EqualTo(OracleK10), "oracle k=10");
        Assert.That(Project(MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 11)), Is.EqualTo(OracleK11), "oracle k=11");
    }

    // M12 — bad k.
    [TestCase(0)]
    [TestCase(-3)]
    public void GetJunctionKmers_KBelowOne_Throws(int k)
    {
        Assert.That(() => MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", k), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "TestSpec M12: k < 1 is invalid");
    }

    [Test]
    public void GetJunctionKmers_InvalidSequences_Throw()
    {
        Assert.That(() => MrnaLinkerLibrary.GetJunctionKmers(null!, "HDH", "ALADGVQKV", 9), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "null left");
        Assert.That(() => MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "", 9), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty right epitope");
        Assert.That(() => MrnaLinkerLibrary.GetJunctionKmers("KLX", "HDH", "ALADGVQKV", 9), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "X outside the standard-20 alphabet (Assumption 4)");
    }

    // S3 — zero-length linker: 18 residues, k = 9 -> 10 windows, 2 inside an epitope -> 8 (INV-4; hand computation).
    [Test]
    public void GetJunctionKmers_ZeroLengthLinker_K9_Returns8()
    {
        var kmers = MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "", "ALADGVQKV", 9);

        var expected = new (int, string)[]
        {
            (1, "LLEEVLLLA"), (2, "LEEVLLLAL"), (3, "EEVLLLALA"), (4, "EVLLLALAD"),
            (5, "VLLLALADG"), (6, "LLLALADGV"), (7, "LLALADGVQ"), (8, "LALADGVQK"),
        };
        Assert.That(Project(kmers), Is.EqualTo(expected),
            "hand computation on KLLEEVLLLALADGVQKV: windows 0 (inside left) and 9 (inside right) excluded (INV-4)");
    }

    // S4 — k larger than the whole window.
    [Test]
    public void GetJunctionKmers_KLargerThanTotal_ReturnsEmpty()
    {
        Assert.That(MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 22), Is.Empty,
            "no window of length 22 fits into 21 residues (window arithmetic)");
        Assert.That(MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 21), Has.Count.EqualTo(1),
            "exactly one window of length 21 = whole string, spans both junctions (hand computation)");
    }

    // C2 — INV-4 sweep: k in 1..20 on Dataset A first junction.
    [Test]
    public void GetJunctionKmers_Sweep_CountFormulaAndBoundaryProperty()
    {
        const string left = "KLLEEVLLL", linker = "HDH", right = "ALADGVQKV";
        const string whole = left + linker + right;

        for (int k = 1; k <= 20; k++)
        {
            var kmers = MrnaLinkerLibrary.GetJunctionKmers(left, linker, right, k);

            int expectedCount = (whole.Length - k + 1) - 2 * Math.Max(0, left.Length - k + 1);
            Assert.That(kmers, Has.Count.EqualTo(expectedCount), $"INV-4 count formula at k={k} (hand computation)");
            foreach (var (start, length, peptide) in kmers)
            {
                Assert.That(length, Is.EqualTo(k), $"k={k}: Length");
                Assert.That(peptide, Is.EqualTo(whole.Substring(start, k)), $"k={k}: peptide is the window at {start}");
                Assert.That(start + k <= left.Length, Is.False, $"INV-4: window {start} not fully inside the left epitope");
                Assert.That(start >= left.Length + linker.Length, Is.False, $"INV-4: window {start} not fully inside the right epitope");
            }
        }
    }

    #endregion

    #region Invariants (randomized, fixed seed)

    // C1 — INV-1/INV-2/INV-3 with random epitopes and catalogue linkers (seed 20261223).
    [Test]
    public void Join_RandomConstructs_LengthAndSliceRoundTrip()
    {
        var rng = new Random(20261223);
        var linkerPool = MrnaLinkerLibrary.Catalogue.Select(e => e.Sequence).ToArray();

        for (int trial = 0; trial < 50; trial++)
        {
            int n = rng.Next(1, 8);
            var epitopes = Enumerable.Range(0, n)
                .Select(_ => new string(Enumerable.Range(0, rng.Next(8, 12)).Select(__ => StandardTwenty[rng.Next(20)]).ToArray()))
                .ToArray();
            var linkers = Enumerable.Range(0, n - 1).Select(_ => linkerPool[rng.Next(linkerPool.Length)]).ToArray();

            var construct = MrnaLinkerLibrary.Join(epitopes, linkers);

            Assert.That(construct.Sequence, Has.Length.EqualTo(epitopes.Sum(e => e.Length) + linkers.Sum(l => l.Length)),
                $"INV-1 (trial {trial}): length = sum of epitope and linker lengths");
            Assert.That(construct.EpitopeSpans, Has.Count.EqualTo(n), $"INV-3 (trial {trial}): one span per epitope");
            Assert.That(construct.LinkerSpans, Has.Count.EqualTo(n - 1), $"INV-3 (trial {trial}): N-1 linker spans");
            for (int i = 0; i < n; i++)
            {
                var (s, e) = construct.EpitopeSpans[i];
                Assert.That(construct.Sequence.Substring(s, e - s), Is.EqualTo(epitopes[i]), $"INV-2 (trial {trial}): epitope {i}");
            }

            for (int i = 0; i < n - 1; i++)
            {
                var (s, e) = construct.LinkerSpans[i];
                Assert.That(construct.Sequence.Substring(s, e - s), Is.EqualTo(linkers[i]), $"INV-2 (trial {trial}): linker {i}");
            }
        }
    }

    #endregion
}
