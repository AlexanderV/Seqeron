// CHROM-CENT-001 — Suprachromosomal-family (SF) assignment (bundled CC0 reference)
// Evidence: docs/Evidence/CHROM-CENT-001-Evidence.md
// TestSpec: tests/TestSpecs/CHROM-CENT-001.md
// Sources:
//   SF taxonomy + A/B-box rule: McNulty SM, Sullivan BA (2018), "Alpha satellite DNA biology"
//     (Chromosome Res; PMC6121732): SF1/SF2 dimeric, SF3 pentameric, SF4 monomeric, SF5 irregular;
//     "A-type monomers include J1, D2, W4, W5, M1, and R2 monomers, while B-type consist of J2, D1,
//     W1-W3, and R1 monomers. B-type monomers contain CENP-B boxes; A-type contain pJalpha boxes."
//   SF classification origin: Shepelev et al. (2009), PLOS Genet 5:e1000641 (CC BY).
//   Bundled reference (CC0): Dfam ALR (DF000000029, A), ALRa (DF000000014, A), ALRb (DF000000015, B);
//     retrieved 2026-06-25 from the Dfam REST API. ALRb carries the 17-bp CENP-B box at consensus
//     position 126; ALR/ALRa do not. (Masumoto et al. 1989 for the CENP-B box.)

using Seqeron.Genomics.Tests.TestData.AlphaSatellite;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for the opt-in suprachromosomal-family (SF) assignment added to CHROM-CENT-001:
/// <see cref="ChromosomeAnalyzer.AssignSuprachromosomalFamily(string, IReadOnlyList{ChromosomeAnalyzer.AlphaSatelliteReferenceMonomer}?)"/>
/// and <see cref="ChromosomeAnalyzer.LoadBundledAlphaSatelliteReference"/>.
/// <para>
/// Arrays are CHM13v2.0 slices, or repeats of the bundled reference monomers.
/// </para>
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_SuprachromosomalFamily_Tests
{
    private static IReadOnlyList<ChromosomeAnalyzer.AlphaSatelliteReferenceMonomer> Ref()
        => ChromosomeAnalyzer.LoadBundledAlphaSatelliteReference();

    /// <summary>Assignment from the A/B-only Dfam reference, which has no family information.</summary>
    private static ChromosomeAnalyzer.SuprachromosomalFamilyResult AssignFromBoxTypes(string sequence) =>
        ChromosomeAnalyzer.AssignSuprachromosomalFamily(sequence, Ref());

    private static string A() => Ref().First(r => r.Name == "ALRa").Sequence;  // A-type, 172 bp
    private static string A171() => Ref().First(r => r.Name == "ALR").Sequence; // A-type, 171 bp
    private static string B() => Ref().First(r => r.Name == "ALRb").Sequence;  // B-type, 169 bp

    private static string Rep(string unit, int n) => string.Concat(Enumerable.Repeat(unit, n));

    #region LoadBundledAlphaSatelliteReference

    // M-SF-1 — bundled CC0 reference loads as the three Dfam consensus monomers with correct A/B type.
    [Test]
    public void LoadBundledAlphaSatelliteReference_ReturnsThreeDfamConsensusMonomers()
    {
        var reference = Ref();

        Assert.That(reference.Count, Is.EqualTo(3),
            "The bundled CC0 reference is exactly the three Dfam alpha-satellite consensus monomers.");

        var alr = reference.First(r => r.Name == "ALR");
        var alra = reference.First(r => r.Name == "ALRa");
        var alrb = reference.First(r => r.Name == "ALRb");

        Assert.Multiple(() =>
        {
            Assert.That(alr.Accession, Is.EqualTo("DF000000029"), "ALR Dfam accession.");
            Assert.That(alr.Sequence.Length, Is.EqualTo(171), "ALR consensus length is 171 bp (Dfam).");
            Assert.That(alr.BoxType, Is.EqualTo(ChromosomeAnalyzer.AlphaSatelliteBoxType.A),
                "ALR has no CENP-B box -> A-type (PMC6121732 A/B rule).");

            Assert.That(alra.Accession, Is.EqualTo("DF000000014"), "ALRa Dfam accession.");
            Assert.That(alra.Sequence.Length, Is.EqualTo(172), "ALRa consensus length is 172 bp (Dfam).");
            Assert.That(alra.BoxType, Is.EqualTo(ChromosomeAnalyzer.AlphaSatelliteBoxType.A),
                "ALRa has no CENP-B box -> A-type.");

            Assert.That(alrb.Accession, Is.EqualTo("DF000000015"), "ALRb Dfam accession.");
            Assert.That(alrb.Sequence.Length, Is.EqualTo(169), "ALRb consensus length is 169 bp (Dfam).");
            Assert.That(alrb.BoxType, Is.EqualTo(ChromosomeAnalyzer.AlphaSatelliteBoxType.B),
                "ALRb carries the CENP-B box -> B-type.");
        });
    }

    // M-SF-2 — the sequence-defined A/B distinction: ALRb carries the 17-bp CENP-B box at consensus
    // position 126; ALR and ALRa do not. This is the basis of the A/B typing.
    [Test]
    public void BundledReference_CenpBBoxPresentOnlyInBTypeAlrb()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.FindCenpBBoxes(B()), Is.EqualTo(new[] { 126 }),
                "ALRb (B-type) carries the 17-bp CENP-B box at consensus position 126 (Masumoto 1989; Dfam).");
            Assert.That(ChromosomeAnalyzer.FindCenpBBoxes(A()), Is.Empty,
                "ALRa (A-type) has no CENP-B box.");
            Assert.That(ChromosomeAnalyzer.FindCenpBBoxes(A171()), Is.Empty,
                "ALR (A-type) has no CENP-B box.");
        });
    }

    #endregion

    #region Family-resolved reference

    [Test]
    public void LoadSuprachromosomalFamilyReference_HasEveryMonomerClassWithItsFamilyAndBoxType()
    {
        // Classes, families and A/B types: McNulty & Sullivan 2018 (PMC6121732); older layers: Logsdon et al. 2024
        // (PMC11062924), pure A type (Shepelev et al. 2009). SF01 has four classes (J3-J6), SF02 seven (D3-D9).
        var reference = ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference();

        Assert.That(reference.Select(m => $"{m.Name} {m.Family} {m.BoxType}"), Is.EqualTo(new[]
        {
            "J1 Sf1 A", "J2 Sf1 B", "D2 Sf2 A", "D1 Sf2 B", "W1 Sf3 B", "W2 Sf3 B", "W3 Sf3 B", "W4 Sf3 A", "W5 Sf3 A",
            "M1 Sf4 A", "Ga Sf4 A", "R2 Sf5 A", "R1 Sf5 B",
            "SF01-1 Sf01 A", "SF01-2 Sf01 B", "SF01-3 Sf01 A", "SF01-4 Sf01 B",
            "SF02-1 Sf02 A", "SF02-2 Sf02 B", "SF02-3 Sf02 B", "SF02-4 Sf02 B", "SF02-5 Sf02 A", "SF02-6 Sf02 A", "SF02-7 Sf02 A",
            "Ha Sf6 A", "Ka Sf7 A", "Oa Sf8 A", "Na Sf8 A", "Ca Sf9 A", "Ba Sf10 A", "Ja Sf11 A", "Aa Sf12 A", "Ia Sf13 A",
            "La Sf14 A", "Fa Sf15 A", "Ea Sf16 A", "Qa Sf17 A"
        }));
    }

    // The family is the first part of the T2T censat array name (S1.. = SF1); support from
    // tools/review/oracles/B19/alpha_satellite_oracle.py. The hor_10_4, hor_19_13, hor_4_3, hor_11_5, hor_20_10, D22Z1,
    // hor_5_1, hor_22_3 and dhor arrays were not used to derive the reference monomers.
    [TestCase("D7Z1", "Sf1", 1.0)]
    [TestCase("hor_10_4", "Sf1", 1.0)]
    [TestCase("hor_19_13", "Sf1", 1.0)]
    [TestCase("hor_4_3", "Sf2", 39.0 / 41)]
    [TestCase("D22Z1", "Sf2", 1.0)]
    [TestCase("D11Z1", "Sf3", 1.0)]
    [TestCase("D17Z1", "Sf3", 42.0 / 48)]
    [TestCase("DXZ1", "Sf3", 30.0 / 36)]
    [TestCase("hor_11_5", "Sf3", 26.0 / 29)]
    [TestCase("DYZ3", "Sf4", 68.0 / 70)]
    [TestCase("hor_20_10", "Sf4", 1.0)]
    [TestCase("hor_5_1", "Sf5", 1.0)]
    [TestCase("hor_22_3", "Sf6", 41.0 / 43)]
    [TestCase("dhor_6_1", "Sf01", 1.0)]
    [TestCase("dhor_8_3", "Sf01", 14.0 / 17)]
    [TestCase("dhor_19_4", "Sf02", 14.0 / 18)]
    [TestCase("dhor_20_4", "Sf02", 16.0 / 17)]
    public void AssignSuprachromosomalFamily_Chm13Array_ReturnsAnnotatedFamily(string slice, string family, double support)
    {
        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(AlphaSatelliteSlices.Get(slice));

        Assert.Multiple(() =>
        {
            Assert.That(result.Family.ToString(), Is.EqualTo(family));
            Assert.That(result.FamilySupport, Is.EqualTo(support).Within(1e-9));
        });
    }

    // Monomeric layers: the annotation says only "mon"; the family is the one of the HumAS-HMMER SF profiles for every monomer
    // of the slice (tools/review/oracles/B19/sf_hmm_oracle.py), also the single SF7 monomer of mon_5_1.
    [TestCase("mon_19_2_sf7", "Sf7", "Ka", 1.0)]
    [TestCase("mon_16_1_sf8", "Sf8", "Oa,Na", 1.0)]
    [TestCase("mon_5_1", "Sf8", "Oa,Na,Ka", 17.0 / 18)]
    [TestCase("mon_10_1_sf9", "Sf9", "Ca", 1.0)]
    [TestCase("mon_8_6_sf10", "Sf10", "Ba", 1.0)]
    [TestCase("mon_12_4_sf11", "Sf11", "Ja", 1.0)]
    [TestCase("mon_X_3_sf12", "Sf12", "Aa", 1.0)]
    [TestCase("mon_X_1_sf13", "Sf13", "Ia", 1.0)]
    [TestCase("mon_7_8_sf16", "Sf16", "Ea", 1.0)]
    public void AssignSuprachromosomalFamily_Chm13MonomericLayer_ReturnsOlderFamily(
        string slice, string family, string classes, double support)
    {
        string array = AlphaSatelliteSlices.Get(slice);
        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array);

        Assert.Multiple(() =>
        {
            Assert.That(result.Family.ToString(), Is.EqualTo(family));
            Assert.That(result.FamilySupport, Is.EqualTo(support).Within(1e-9));
            Assert.That(result.MonomersPerUnit, Is.EqualTo(1));
            Assert.That(ChromosomeAnalyzer.DecomposeAlphaSatellite(array).Select(m => m.Reference.Name).Distinct(),
                Is.EquivalentTo(classes.Split(',')));
        });
    }

    // SF8 is the dimeric layer (H1H2, alternating "in an imperfect manner": Shepelev et al. 2009, Text S1). Class order from
    // tools/review/oracles/B19/monomer_decomposition.py; the HumAS-HMMER profiles differ in one monomer of each slice.
    [TestCase("mon_16_1_sf8", "Oa' Oa' Oa' Na' Oa' Na' Na' Oa' Na' Oa' Na' Oa' Na' Oa' Na' Oa' Na'")]
    [TestCase("mon_5_1", "Oa Na Ka Oa Na Oa Na Oa Na Oa Na Oa Na Oa Na Oa Na Oa")]
    public void DecomposeAlphaSatellite_Sf8Layer_AlternatesOaAndNa(string slice, string expected)
    {
        var monomers = ChromosomeAnalyzer.DecomposeAlphaSatellite(AlphaSatelliteSlices.Get(slice));

        Assert.That(string.Join(" ", monomers.Select(m => m.Reference.Name + (m.IsReverseStrand ? "'" : ""))), Is.EqualTo(expected));
    }

    // Families without an array in CHM13v2.0 (SF14, SF15, SF17): the published consensus itself.
    [TestCase("La", "Sf14")]
    [TestCase("Fa", "Sf15")]
    [TestCase("Qa", "Sf17")]
    public void AssignSuprachromosomalFamily_PublishedConsensusArray_ReturnsItsFamily(string name, string family)
    {
        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(Rep(AlphaSatelliteSlices.Consensus(name), 5));

        Assert.That(result.Family.ToString(), Is.EqualTo(family));
        Assert.That(result.BestReferenceName, Is.EqualTo(name));
    }

    [Test]
    public void AssignSuprachromosomalFamily_ReverseStrandArray_ReportsPatternOnTheAlphaStrand()
    {
        string array = AlphaSatelliteSlices.Get("D7Z1");

        var forward = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array);
        var reverse = ChromosomeAnalyzer.AssignSuprachromosomalFamily(DnaSequence.GetReverseComplementString(array));

        Assert.Multiple(() =>
        {
            Assert.That(reverse.Family, Is.EqualTo(forward.Family));
            Assert.That(reverse.MonomersPerUnit, Is.EqualTo(6));
            Assert.That(string.Concat(forward.BoxTypePattern), Is.EqualTo("ABABAB").Or.EqualTo("BABABA"), "J1-J2 dimers");
            Assert.That(string.Concat(reverse.BoxTypePattern), Is.EqualTo(string.Concat(forward.BoxTypePattern)));
        });
    }

    [Test]
    public void AssignSuprachromosomalFamily_FamilyTie_IsUnknown()
    {
        string sequence = AlphaSatelliteSlices.Consensus("J1") + AlphaSatelliteSlices.Consensus("D2");

        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(sequence);

        Assert.That(result.IsAlphaSatellite, Is.True);
        Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown));
        Assert.That(result.FamilySupport, Is.EqualTo(0.5));
    }

    // Dfam reference (A/B types only). Arrays whose types do not identify a family used to be reported as SF4 or SF5.
    [TestCase("D7Z1", "Sf1OrSf2Dimeric")]
    [TestCase("hor_19_13", "Sf1OrSf2Dimeric")]
    [TestCase("DXZ1", "Unknown")]
    [TestCase("D17Z1", "Unknown")]
    [TestCase("D22Z1", "Unknown")]
    [TestCase("hor_5_1", "Unknown")]
    [TestCase("hor_22_3", "Unknown")]
    [TestCase("DYZ3", "Unknown")]
    public void AssignSuprachromosomalFamily_Chm13Array_FromBoxTypesOnly(string slice, string family)
    {
        var result = AssignFromBoxTypes(AlphaSatelliteSlices.Get(slice));

        Assert.That(result.IsAlphaSatellite, Is.True);
        Assert.That(result.Family.ToString(), Is.EqualTo(family));
        Assert.That(result.FamilySupport, Is.NaN);
    }

    #endregion

    #region AssignSuprachromosomalFamily — SF rules

    // M-SF-3 — monomeric M1 array (A-type) -> SF4. From box types alone it is Unknown: SF6 is A-type as well.
    [Test]
    public void AssignSuprachromosomalFamily_MonomericM1Array_ReturnsSf4()
    {
        string array = Rep(AlphaSatelliteSlices.Consensus("M1"), 8);

        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array);

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True);
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Sf4));
            Assert.That(result.MonomersPerUnit, Is.EqualTo(1), "Homogeneous monomeric array -> period 1.");
            Assert.That(result.BoxTypePattern, Is.EqualTo(new[] { ChromosomeAnalyzer.AlphaSatelliteBoxType.A }));
            Assert.That(result.BestReferenceName, Is.EqualTo("M1"));
            Assert.That(result.MeanReferenceIdentity, Is.EqualTo(100.0));
            Assert.That(AssignFromBoxTypes(array).Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown));
        });
    }

    // M-SF-4 — dimeric A.B array (J1.J2 / D1.D2 are A+B per unit) -> {SF1, SF2}.
    [Test]
    public void AssignSuprachromosomalFamily_DimericABArray_ReturnsSf1OrSf2Dimeric()
    {
        var result = AssignFromBoxTypes(Rep(A() + B(), 6));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True, "Dimer of real alpha-satellite monomers.");
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Sf1OrSf2Dimeric),
                "Dimeric (period 2) A+B is the SF1/SF2 signature; the CC0 reference cannot separate SF1 from SF2.");
            Assert.That(result.MonomersPerUnit, Is.EqualTo(2), "A-B dimer -> period 2.");
            Assert.That(result.BoxTypePattern, Is.EqualTo(new[]
                {
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.A,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.B
                }),
                "One A-type then one B-type monomer per HOR unit.");
        });
    }

    // The dimeric SF1/SF2 signature is ONE A-type + ONE B-type monomer per unit (J1=A·J2=B, D1=B·D2=A; McNulty & Sullivan
    // 2018, PMC6121732); a period-2 unit of two A-type monomers (ALR·ALRa, 83.7% identical) is not.
    [Test]
    public void AssignSuprachromosomalFamily_DimericAAArray_IsNotSf1OrSf2()
    {
        var result = AssignFromBoxTypes(Rep(A171() + A(), 6));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True);
            Assert.That(result.MonomersPerUnit, Is.EqualTo(2), "Two distinct A-type monomers alternate -> period 2.");
            Assert.That(result.BoxTypePattern, Is.EqualTo(new[]
                {
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.A,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.A
                }));
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown),
                "A·A dimer lacks the B-type (CENP-B box) member of every SF1/SF2 unit.");
        });
    }

    // Review 2026-09 — a homogeneous B-type-only monomeric array matches no SF: SF4 (M1) is A-type and
    // SF5 is an irregular MIX of R1 (B) and R2 (A) (McNulty & Sullivan 2018; Shepelev 2009) -> Unknown.
    [Test]
    public void AssignSuprachromosomalFamily_MonomericBOnlyArray_IsUnknown()
    {
        var result = AssignFromBoxTypes(Rep(B(), 8));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True);
            Assert.That(result.MonomersPerUnit, Is.EqualTo(1));
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown),
                "B-only monomeric array is neither SF4 (A-type M1) nor SF5 (irregular R1/R2 mix).");
        });
    }

    // M-SF-5 — pentameric 3 B-type + 2 A-type unit (W1-W3 = B, W4-W5 = A) -> SF3.
    [Test]
    public void AssignSuprachromosomalFamily_PentamericThreeBTwoA_ReturnsSf3()
    {
        // The five SF3 consensus monomers W1-W5, with their A/B types but without family.
        string unit = string.Concat(Enumerable.Range(1, 5).Select(i => AlphaSatelliteSlices.Consensus($"W{i}")));

        var boxTypesOnly = ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference()
            .Select(m => m with { Family = ChromosomeAnalyzer.SuprachromosomalFamily.Unknown }).ToList();
        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(Rep(unit, 6), boxTypesOnly);

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True, "Pentamer of alpha-satellite monomers.");
            Assert.That(result.MonomersPerUnit, Is.EqualTo(5), "Five distinct monomers per repeated unit -> period 5.");
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Sf3),
                "Pentameric BBBAA is the SF3 signature (W1-W5; PMC6121732).");
            Assert.That(result.BoxTypePattern, Is.EqualTo(new[]
                {
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.B,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.B,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.B,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.A,
                    ChromosomeAnalyzer.AlphaSatelliteBoxType.A
                }),
                "W1-W3 are B-type, W4-W5 are A-type (PMC6121732).");
        });
    }

    // M-SF-6 — irregular R1 (B) / R2 (A) order -> SF5 by the monomer classes; box types alone do not identify it.
    [Test]
    public void AssignSuprachromosomalFamily_IrregularR1R2Array_ReturnsSf5()
    {
        string r1 = AlphaSatelliteSlices.Consensus("R1"), r2 = AlphaSatelliteSlices.Consensus("R2");
        string array = r2 + r1 + r2 + r2 + r1 + r1 + r2;

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.AssignSuprachromosomalFamily(array).Family,
                Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Sf5));
            Assert.That(AssignFromBoxTypes(array).Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown));
        });
    }

    // M-SF-7 — random non-alpha-satellite sequence -> not alpha-satellite, Unknown.
    [Test]
    public void AssignSuprachromosomalFamily_RandomSequence_NotAlphaSatelliteUnknown()
    {
        var rng = new Random(1234); // fixed seed -> deterministic
        string random = string.Concat(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]));

        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(random);

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.False,
                "Random DNA does not clear the 65% identity gate to the alpha-satellite reference.");
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown),
                "No SF is assigned to a non-alpha-satellite sequence.");
            Assert.That(result.BestReferenceName, Is.Null, "No reference monomer matched.");
        });
    }

    // M-SF-8 — opt-in addition is byte-additive: the existing detectors are unchanged on a fixed array.
    [Test]
    public void AssignSuprachromosomalFamily_DoesNotChangeExistingDetectors()
    {
        string array = Rep(A() + B(), 6);

        var alphaBefore = ChromosomeAnalyzer.DetectAlphaSatellite(array);
        var horBefore = ChromosomeAnalyzer.DetectHigherOrderRepeat(array);

        // Invoke the new opt-in method.
        _ = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array);

        var alphaAfter = ChromosomeAnalyzer.DetectAlphaSatellite(array);
        var horAfter = ChromosomeAnalyzer.DetectHigherOrderRepeat(array);

        Assert.Multiple(() =>
        {
            Assert.That(alphaAfter, Is.EqualTo(alphaBefore), "DetectAlphaSatellite result is unchanged (additive contract).");
            Assert.That(horAfter, Is.EqualTo(horBefore), "DetectHigherOrderRepeat result is unchanged (additive contract).");
        });
    }

    #endregion

    #region Caller-supplied reference / case / sanity (Should / Could)

    // S-SF-1 — a caller-supplied reference overrides the bundled set.
    [Test]
    public void AssignSuprachromosomalFamily_CallerSuppliedReference_IsUsed()
    {
        var custom = new List<ChromosomeAnalyzer.AlphaSatelliteReferenceMonomer>
        {
            new("CUSTOM_A", "NA", A(), ChromosomeAnalyzer.AlphaSatelliteBoxType.A, ChromosomeAnalyzer.SuprachromosomalFamily.Sf4)
        };

        var result = ChromosomeAnalyzer.AssignSuprachromosomalFamily(Rep(A(), 6), custom);

        Assert.Multiple(() =>
        {
            Assert.That(result.IsAlphaSatellite, Is.True, "Monomers match the caller-supplied reference.");
            Assert.That(result.BestReferenceName, Is.EqualTo("CUSTOM_A"),
                "The best match comes from the caller-supplied reference, not the bundled set.");
            Assert.That(result.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Sf4),
                "The family is that of the caller's monomer.");
        });
    }

    // S-SF-2 — case insensitivity.
    [Test]
    public void AssignSuprachromosomalFamily_IsCaseInsensitive()
    {
        string array = Rep(A() + B(), 6);

        var upper = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array.ToUpperInvariant(), Ref());
        var lower = ChromosomeAnalyzer.AssignSuprachromosomalFamily(array.ToLowerInvariant(), Ref());

        // The record holds an IReadOnlyList (reference-equality in the synthesized record equality),
        // so compare the meaningful fields explicitly.
        Assert.Multiple(() =>
        {
            Assert.That(lower.IsAlphaSatellite, Is.EqualTo(upper.IsAlphaSatellite), "Same alpha-satellite call.");
            Assert.That(lower.Family, Is.EqualTo(upper.Family), "Same family.");
            Assert.That(lower.MonomersPerUnit, Is.EqualTo(upper.MonomersPerUnit), "Same period.");
            Assert.That(lower.BestReferenceName, Is.EqualTo(upper.BestReferenceName), "Same best reference.");
            Assert.That(lower.MeanReferenceIdentity, Is.EqualTo(upper.MeanReferenceIdentity).Within(1e-10), "Same identity.");
            Assert.That(lower.BoxTypePattern, Is.EqualTo(upper.BoxTypePattern), "Same A/B pattern.");
        });
    }

    // C-SF-1 — mean reference identity is a valid percentage and higher for real alpha than random.
    [Test]
    public void AssignSuprachromosomalFamily_MeanReferenceIdentity_HigherForAlphaThanRandom()
    {
        var rng = new Random(99);
        string random = string.Concat(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]));

        double alphaId = AssignFromBoxTypes(Rep(A(), 4)).MeanReferenceIdentity;
        double randomId = ChromosomeAnalyzer.AssignSuprachromosomalFamily(random).MeanReferenceIdentity;

        Assert.Multiple(() =>
        {
            Assert.That(alphaId, Is.InRange(0.0, 100.0), "Identity is a percentage in [0,100].");
            Assert.That(randomId, Is.InRange(0.0, 100.0), "Identity is a percentage in [0,100].");
            Assert.That(alphaId, Is.GreaterThan(randomId),
                "A real alpha-satellite monomer is closer to the reference than random DNA.");
        });
    }

    #endregion

    #region Edge cases

    // Empty / null / too-short / empty-reference.
    [Test]
    public void AssignSuprachromosomalFamily_EmptyOrNullOrShort_NotAlphaSatelliteUnknown()
    {
        var empty = ChromosomeAnalyzer.AssignSuprachromosomalFamily("");
        var nul = ChromosomeAnalyzer.AssignSuprachromosomalFamily(null!);
        var shortSeq = ChromosomeAnalyzer.AssignSuprachromosomalFamily(new string('A', 100)); // < 171

        Assert.Multiple(() =>
        {
            Assert.That(empty.IsAlphaSatellite, Is.False, "Empty -> not alpha-satellite.");
            Assert.That(empty.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown), "Empty -> Unknown.");
            Assert.That(empty.MonomersPerUnit, Is.EqualTo(0), "Empty -> no monomers.");
            Assert.That(empty.BoxTypePattern, Is.Empty, "Empty -> empty pattern.");

            Assert.That(nul.IsAlphaSatellite, Is.False, "Null -> not alpha-satellite.");
            Assert.That(nul.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown), "Null -> Unknown.");

            Assert.That(shortSeq.IsAlphaSatellite, Is.False, "Shorter than one monomer -> not alpha-satellite.");
            Assert.That(shortSeq.Family, Is.EqualTo(ChromosomeAnalyzer.SuprachromosomalFamily.Unknown), "Short -> Unknown.");
        });
    }

    [Test]
    public void AssignSuprachromosomalFamily_EmptyReference_Throws()
    {
        var emptyRef = new List<ChromosomeAnalyzer.AlphaSatelliteReferenceMonomer>();

        Assert.Throws<ArgumentException>(
            () => ChromosomeAnalyzer.AssignSuprachromosomalFamily(Rep(A(), 4), emptyRef),
            "An empty reference set is rejected.");
    }

    #endregion
}
