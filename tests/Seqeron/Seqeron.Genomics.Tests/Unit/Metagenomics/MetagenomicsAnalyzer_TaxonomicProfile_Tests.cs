namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Tests for META-PROF-001: Taxonomic Profile Generation.
/// Canonical method: <see cref="MetagenomicsAnalyzer.GenerateTaxonomicProfile"/>
/// </summary>
/// <remarks>
/// Evidence sources:
/// - Wikipedia (Metagenomics): Taxonomic profiling, relative abundance normalization
/// - Shannon (1948): Shannon diversity index formula
/// - Simpson (1949): Simpson concentration index formula
/// - Segata et al. (2012): MetaPhlAn paper on taxonomic profiling
/// </remarks>
[TestFixture]
public class MetagenomicsAnalyzer_TaxonomicProfile_Tests
{
    #region Test Data Helpers

    private static MetagenomicsAnalyzer.TaxonomicClassification CreateClassification(
        string readId,
        string kingdom,
        string phylum = "",
        string genus = "",
        string species = "")
    {
        return new MetagenomicsAnalyzer.TaxonomicClassification(
            ReadId: readId,
            TaxonId: 100,
            TaxonName: species,
            Rank: "species",
            RtlScore: 100,
            Confidence: 0.9,
            MatchedKmers: 100,
            TotalKmers: 110,
            Kingdom: kingdom,
            Phylum: phylum,
            Class: "",
            Order: "",
            Family: "",
            Genus: genus,
            Species: species);
    }

    private static MetagenomicsAnalyzer.TaxonomicClassification CreateUnclassified(string readId)
    {
        return new MetagenomicsAnalyzer.TaxonomicClassification(
            ReadId: readId,
            TaxonId: TaxonomyTree.RootId,
            TaxonName: "root",
            Rank: "root",
            RtlScore: 0,
            Confidence: 0,
            MatchedKmers: 0,
            TotalKmers: 110,
            Kingdom: "Unclassified",
            Phylum: "",
            Class: "",
            Order: "",
            Family: "",
            Genus: "",
            Species: "");
    }

    #endregion

    #region Abundance Tests

    /// <summary>
    /// M1: Empty input returns TotalReads=0, ClassifiedReads=0, empty abundances.
    /// Evidence: Standard robustness requirement.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_EmptyInput_ReturnsEmptyProfile()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>();

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(0));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(0));
            Assert.That(profile.KingdomAbundance, Is.Empty);
            Assert.That(profile.PhylumAbundance, Is.Empty);
            Assert.That(profile.GenusAbundance, Is.Empty);
            Assert.That(profile.SpeciesAbundance, Is.Empty);
            Assert.That(profile.ShannonDiversity, Is.EqualTo(0));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(0));
        });
    }

    /// <summary>
    /// M2: Single classified read produces abundance=1.0 for that taxon.
    /// Evidence: Abundance formula (count / total = 1/1 = 1.0).
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_SingleClassification_AbundanceIsOne()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("read1", "Bacteria", "Proteobacteria", "Escherichia", "coli")
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(1));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(1));
            Assert.That(profile.KingdomAbundance["Bacteria"], Is.EqualTo(1.0));
            Assert.That(profile.PhylumAbundance["Proteobacteria"], Is.EqualTo(1.0));
            Assert.That(profile.GenusAbundance["Escherichia"], Is.EqualTo(1.0));
            Assert.That(profile.SpeciesAbundance["coli"], Is.EqualTo(1.0));
        });
    }

    /// <summary>
    /// M8: Sum of kingdom abundances ≈ 1.0.
    /// Evidence: Normalization invariant (abundances are fractions).
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_MultipleClassifications_AbundancesSumToOne()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Bacteria", "P1", "G1", "sp2"),
            CreateClassification("r3", "Archaea", "P2", "G2", "sp3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        double kingdomSum = profile.KingdomAbundance.Values.Sum();
        double speciesSum = profile.SpeciesAbundance.Values.Sum();

        Assert.Multiple(() =>
        {
            Assert.That(kingdomSum, Is.EqualTo(1.0).Within(0.001));
            Assert.That(speciesSum, Is.EqualTo(1.0).Within(0.001));
        });
    }

    /// <summary>
    /// M14: Multiple taxa with equal counts produce equal abundances.
    /// Evidence: Fair distribution under uniformity.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_EqualCounts_ProduceEqualAbundances()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Archaea", "P2", "G2", "sp2"),
            CreateClassification("r3", "Eukarya", "P3", "G3", "sp3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        double expectedAbundance = 1.0 / 3.0;

        Assert.Multiple(() =>
        {
            Assert.That(profile.KingdomAbundance["Bacteria"], Is.EqualTo(expectedAbundance).Within(0.001));
            Assert.That(profile.KingdomAbundance["Archaea"], Is.EqualTo(expectedAbundance).Within(0.001));
            Assert.That(profile.KingdomAbundance["Eukarya"], Is.EqualTo(expectedAbundance).Within(0.001));
        });
    }

    /// <summary>
    /// M13: Empty rank values are filtered from rank-specific abundances.
    /// Evidence: Implementation note — clean output requirement.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_EmptyRankValues_FilteredFromAbundance()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "", "", ""),  // Only kingdom populated
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.KingdomAbundance, Has.Count.EqualTo(1));
            Assert.That(profile.PhylumAbundance, Is.Empty);
            Assert.That(profile.GenusAbundance, Is.Empty);
            Assert.That(profile.SpeciesAbundance, Is.Empty);
        });
    }

    #endregion

    #region Unclassified Handling Tests

    /// <summary>
    /// M3, M6: Unclassified reads are excluded from ClassifiedReads count.
    /// Evidence: MetaPhlAn documentation — unclassified excluded from profiling.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_UnclassifiedReads_ExcludedFromClassifiedCount()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("read1", "Bacteria", "Proteobacteria", "Escherichia", "coli"),
            CreateUnclassified("read2"),
            CreateUnclassified("read3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(3));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(1));
        });
    }

    /// <summary>
    /// M4: Unclassified reads are excluded from abundance denominator.
    /// Evidence: MetaPhlAn/Wikipedia — abundance = count / classified_total.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_UnclassifiedReads_ExcludedFromAbundanceDenominator()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateUnclassified("r2"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // Single classified read should have abundance 1.0 (not 0.5)
        Assert.That(profile.KingdomAbundance["Bacteria"], Is.EqualTo(1.0));
    }

    /// <summary>
    /// Edge case: All reads unclassified produces empty abundances.
    /// Evidence: Logical extension of M3/M4.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_AllUnclassified_ReturnsEmptyAbundances()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateUnclassified("r1"),
            CreateUnclassified("r2"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(2));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(0));
            Assert.That(profile.KingdomAbundance, Is.Empty);
        });
    }

    #endregion

    #region Read Count Invariants

    /// <summary>
    /// M5: TotalReads equals input classification count.
    /// Evidence: Basic counting invariant.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_TotalReads_EqualsInputCount()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Archaea", "P2", "G2", "sp2"),
            CreateUnclassified("r3"),
            CreateClassification("r4", "Bacteria", "P1", "G1", "sp3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.That(profile.TotalReads, Is.EqualTo(4));
    }

    /// <summary>
    /// M7: ClassifiedReads is less than or equal to TotalReads.
    /// Evidence: Logical bound invariant. Verified with exact values to prevent trivial pass.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_ClassifiedReads_LessThanOrEqualToTotalReads()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateUnclassified("r2"),
            CreateClassification("r3", "Archaea", "P2", "G2", "sp2"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(3));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(2));
            Assert.That(profile.ClassifiedReads, Is.LessThanOrEqualTo(profile.TotalReads));
        });
    }

    #endregion

    #region Diversity Metrics Tests

    /// <summary>
    /// M11: Single species produces Shannon = 0.
    /// Evidence: Shannon (1948) — entropy is zero when outcome is certain.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_SingleSpecies_ShannonIsZero()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Bacteria", "P1", "G1", "sp1"),  // Same species
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.That(profile.ShannonDiversity, Is.EqualTo(0).Within(0.001));
    }

    /// <summary>
    /// M12: Single species produces Simpson = 1.0.
    /// Evidence: Simpson (1949) — concentration is 1 when only one species.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_SingleSpecies_SimpsonIsOne()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Bacteria", "P1", "G1", "sp1"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.That(profile.SimpsonDiversity, Is.EqualTo(1.0).Within(0.001));
    }

    /// <summary>
    /// M9: Shannon diversity is non-negative.
    /// Evidence: Shannon formula — H = -Σp·ln(p). For 3 uniform species: H = ln(3) ≈ 1.0986.
    /// Exact value inherently proves ≥ 0.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_ShannonDiversity_IsNonNegative()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Archaea", "P2", "G2", "sp2"),
            CreateClassification("r3", "Eukarya", "P3", "G3", "sp3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // 3 uniform species → H = -3×(1/3×ln(1/3)) = ln(3)
        double expectedShannon = Math.Log(3);
        Assert.That(profile.ShannonDiversity, Is.EqualTo(expectedShannon).Within(0.001));
    }

    /// <summary>
    /// M10: Simpson diversity is in range [0, 1].
    /// Evidence: Simpson formula — λ = Σpᵢ². Non-uniform distribution to avoid overlap with S2.
    /// For species counts [2,1,1] → p = [0.5, 0.25, 0.25], λ = 0.25 + 0.0625 + 0.0625 = 0.375.
    /// Exact value inherently proves ∈ [0, 1].
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_SimpsonDiversity_InZeroOneRange()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            CreateClassification("r2", "Bacteria", "P1", "G1", "sp1"),  // Same species as r1
            CreateClassification("r3", "Archaea", "P2", "G2", "sp2"),
            CreateClassification("r4", "Eukarya", "P3", "G3", "sp3"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // Species counts: sp1=2, sp2=1, sp3=1 → p = [0.5, 0.25, 0.25]
        // Simpson λ = 0.5² + 0.25² + 0.25² = 0.25 + 0.0625 + 0.0625 = 0.375
        Assert.That(profile.SimpsonDiversity, Is.EqualTo(0.375).Within(0.001));
    }

    /// <summary>
    /// S1: Uniform distribution produces expected Shannon value.
    /// Evidence: Shannon theory — H = ln(n) for uniform distribution of n species.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_UniformDistribution_ExpectedShannonValue()
    {
        // 4 species, each appearing once → uniform distribution
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "K1", "P1", "G1", "sp1"),
            CreateClassification("r2", "K2", "P2", "G2", "sp2"),
            CreateClassification("r3", "K3", "P3", "G3", "sp3"),
            CreateClassification("r4", "K4", "P4", "G4", "sp4"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // Expected Shannon = ln(4) ≈ 1.386
        double expectedShannon = Math.Log(4);
        Assert.That(profile.ShannonDiversity, Is.EqualTo(expectedShannon).Within(0.01));
    }

    /// <summary>
    /// S2: Uniform distribution produces expected Simpson value.
    /// Evidence: Simpson theory — D = 1/n for uniform distribution of n species.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_UniformDistribution_ExpectedSimpsonValue()
    {
        // 4 species, each appearing once → uniform distribution
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "K1", "P1", "G1", "sp1"),
            CreateClassification("r2", "K2", "P2", "G2", "sp2"),
            CreateClassification("r3", "K3", "P3", "G3", "sp3"),
            CreateClassification("r4", "K4", "P4", "G4", "sp4"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // Expected Simpson = 4 × (1/4)² = 4 × 1/16 = 1/4 = 0.25
        double expectedSimpson = 0.25;
        Assert.That(profile.SimpsonDiversity, Is.EqualTo(expectedSimpson).Within(0.01));
    }

    /// <summary>
    /// S4: High skew produces exact Shannon and Simpson per formulas.
    /// Evidence: Shannon H = -Σ(p·ln(p)), Simpson λ = Σp².
    /// For p = [0.9, 0.1]: H = -(0.9·ln(0.9) + 0.1·ln(0.1)) ≈ 0.325, λ = 0.9² + 0.1² = 0.82.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_HighSkew_ExactShannonAndSimpson()
    {
        // Dominant species (9 reads) vs rare species (1 read)
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>();
        for (int i = 0; i < 9; i++)
        {
            classifications.Add(CreateClassification($"r{i}", "Bacteria", "P1", "G1", "dominant"));
        }
        classifications.Add(CreateClassification("r9", "Archaea", "P2", "G2", "rare"));

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        // Shannon: H = -(0.9·ln(0.9) + 0.1·ln(0.1))
        double expectedShannon = -(0.9 * Math.Log(0.9) + 0.1 * Math.Log(0.1));
        // Simpson: λ = 0.9² + 0.1² = 0.82
        double expectedSimpson = 0.9 * 0.9 + 0.1 * 0.1;

        Assert.Multiple(() =>
        {
            Assert.That(profile.ShannonDiversity, Is.EqualTo(expectedShannon).Within(0.001));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(expectedSimpson).Within(0.001));
        });
    }

    /// <summary>
    /// S3: All ranks have consistent total abundances when all reads are fully populated.
    /// Evidence: Cross-rank consistency — each rank's abundances should sum to 1.0
    /// when all classified reads have non-empty values at every rank.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_AllRanksPopulated_ConsistentTotals()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "Proteobacteria", "Escherichia", "coli"),
            CreateClassification("r2", "Bacteria", "Firmicutes", "Bacillus", "subtilis"),
            CreateClassification("r3", "Archaea", "Euryarchaeota", "Methanobacterium", "smithii"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.KingdomAbundance.Values.Sum(), Is.EqualTo(1.0).Within(0.001));
            Assert.That(profile.PhylumAbundance.Values.Sum(), Is.EqualTo(1.0).Within(0.001));
            Assert.That(profile.GenusAbundance.Values.Sum(), Is.EqualTo(1.0).Within(0.001));
            Assert.That(profile.SpeciesAbundance.Values.Sum(), Is.EqualTo(1.0).Within(0.001));
        });
    }

    /// <summary>
    /// Edge case: Classification with empty Kingdom is excluded from abundance,
    /// matching classifiedReads predicate.
    /// Evidence: MetaPhlAn — only fully classified reads contribute to profile.
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_EmptyKingdom_ExcludedFromProfile()
    {
        var classifications = new List<MetagenomicsAnalyzer.TaxonomicClassification>
        {
            CreateClassification("r1", "Bacteria", "P1", "G1", "sp1"),
            new MetagenomicsAnalyzer.TaxonomicClassification(
                ReadId: "r2", TaxonId: 0, TaxonName: "", Rank: "", RtlScore: 0,
                Confidence: 0.5, MatchedKmers: 50, TotalKmers: 110,
                Kingdom: "", Phylum: "P2", Class: "", Order: "",
                Family: "", Genus: "G2", Species: "sp2"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications);

        Assert.Multiple(() =>
        {
            Assert.That(profile.TotalReads, Is.EqualTo(2));
            Assert.That(profile.ClassifiedReads, Is.EqualTo(1));
            // Only "Bacteria" classified: sp1 should have abundance 1.0
            Assert.That(profile.SpeciesAbundance["sp1"], Is.EqualTo(1.0));
            Assert.That(profile.SpeciesAbundance.ContainsKey("sp2"), Is.False);
        });
    }

    #endregion

    #region Reference cross-check (scikit-bio 0.7.4)

    /// <summary>
    /// R1: species counts [5,3,2] — Shannon and Simpson λ match scikit-bio 0.7.4
    /// <c>alpha.shannon([5,3,2]) = 1.0296530140645737</c> (natural log) and
    /// <c>alpha.dominance([5,3,2]) = 0.38</c> (Σpᵢ², Simpson 1949).
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_SpeciesCounts532_MatchesScikitBio()
    {
        var reads = new List<MetagenomicsAnalyzer.TaxonomicClassification>();
        int n = 0;
        foreach (var (sp, count) in new[] { ("spA", 5), ("spB", 3), ("spC", 2) })
            for (int i = 0; i < count; i++)
                reads.Add(CreateClassification($"r{n++}", "Bacteria", "P1", "G1", sp));

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads);

        Assert.Multiple(() =>
        {
            Assert.That(profile.ShannonDiversity, Is.EqualTo(1.0296530140645737).Within(1e-12));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(0.38).Within(1e-12));
            Assert.That(profile.SpeciesAbundance["spA"], Is.EqualTo(0.5).Within(1e-12));
        });
    }

    /// <summary>
    /// R2: 4 extra reads resolved only to genus. Species abundances use the classified-read
    /// denominator (5/14, 3/14, 2/14; sum 10/14 &lt; 1), while diversity is computed on the
    /// species-level count table [5,3,2] only, so it still equals scikit-bio's values for [5,3,2].
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_GenusOnlyReads_DiversityOnSpeciesCountsOnly()
    {
        var reads = new List<MetagenomicsAnalyzer.TaxonomicClassification>();
        int n = 0;
        foreach (var (sp, count) in new[] { ("spA", 5), ("spB", 3), ("spC", 2) })
            for (int i = 0; i < count; i++)
                reads.Add(CreateClassification($"r{n++}", "Bacteria", "P1", "G1", sp));
        for (int i = 0; i < 4; i++)
            reads.Add(CreateClassification($"r{n++}", "Bacteria", "P1", "G1", ""));

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads);

        Assert.Multiple(() =>
        {
            Assert.That(profile.ClassifiedReads, Is.EqualTo(14));
            Assert.That(profile.GenusAbundance["G1"], Is.EqualTo(1.0).Within(1e-12));
            Assert.That(profile.SpeciesAbundance["spA"], Is.EqualTo(5.0 / 14).Within(1e-12));
            Assert.That(profile.SpeciesAbundance["spB"], Is.EqualTo(3.0 / 14).Within(1e-12));
            Assert.That(profile.SpeciesAbundance["spC"], Is.EqualTo(2.0 / 14).Within(1e-12));
            Assert.That(profile.SpeciesAbundance.Values.Sum(), Is.EqualTo(10.0 / 14).Within(1e-12));
            Assert.That(profile.ShannonDiversity, Is.EqualTo(1.0296530140645737).Within(1e-12));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(0.38).Within(1e-12));
        });
    }

    /// <summary>
    /// R3: profile diversity is the same computation as <see cref="MetagenomicsAnalyzer.CalculateAlphaDiversity"/>
    /// applied to the species abundances (no duplicated formula).
    /// </summary>
    [Test]
    public void GenerateTaxonomicProfile_DiversityEqualsAlphaDiversityOfSpeciesAbundance()
    {
        var reads = new List<MetagenomicsAnalyzer.TaxonomicClassification>();
        int n = 0;
        foreach (var (sp, count) in new[] { ("spA", 7), ("spB", 2), ("spC", 1), ("spD", 1) })
            for (int i = 0; i < count; i++)
                reads.Add(CreateClassification($"r{n++}", "Bacteria", "P1", "G1", sp));
        reads.Add(CreateClassification($"r{n}", "Bacteria", "P1", "G2", ""));

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads);
        var alpha = MetagenomicsAnalyzer.CalculateAlphaDiversity(profile.SpeciesAbundance);

        Assert.Multiple(() =>
        {
            Assert.That(profile.ShannonDiversity, Is.EqualTo(alpha.ShannonIndex).Within(1e-15));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(alpha.SimpsonIndex).Within(1e-15));
        });
    }

    #endregion

    #region A1-13 / A1-14: all seven ranks, homonyms keyed by lineage and taxon id

    // Two genera named Bacillus: the bacterium (NCBI 1386) and the stick insect (NCBI 55087). Lineage rows and
    // per-taxid clade counts are the KrakenTools make_kreport.py / kreport2mpa.py semantics
    // (tools/review/oracles/B17/profile_oracle.py).
    private static TaxonomyTree HomonymTree() => new(new[]
    {
        new TaxonNode(1, "root", "no rank", 1),
        new TaxonNode(2, "Bacteria", "superkingdom", 1),
        new TaxonNode(1239, "Bacillota", "phylum", 2),
        new TaxonNode(91061, "Bacilli", "class", 1239),
        new TaxonNode(1385, "Bacillales", "order", 91061),
        new TaxonNode(186817, "Bacillaceae", "family", 1385),
        new TaxonNode(1386, "Bacillus", "genus", 186817),
        new TaxonNode(1423, "Bacillus subtilis", "species", 1386),
        new TaxonNode(2759, "Eukaryota", "superkingdom", 1),
        new TaxonNode(33208, "Metazoa", "kingdom", 2759),
        new TaxonNode(6656, "Arthropoda", "phylum", 33208),
        new TaxonNode(50557, "Insecta", "class", 6656),
        new TaxonNode(7022, "Phasmatodea", "order", 50557),
        new TaxonNode(55086, "Bacillidae", "family", 7022),
        new TaxonNode(55087, "Bacillus", "genus", 55086),
        new TaxonNode(55088, "Bacillus rossius", "species", 55087),
    });

    private static List<MetagenomicsAnalyzer.TaxonomicClassification> HomonymReads(TaxonomyTree tree)
    {
        var database = new Dictionary<string, int> { ["AAAC"] = 1423, ["AAAG"] = 1386, ["AACA"] = 55088 };
        return MetagenomicsAnalyzer.ClassifyReads(
            new[] { ("r1", "AAAC"), ("r2", "AAAC"), ("r3", "AAAG"), ("r4", "AACA") }, database, tree, 4).ToList();
    }

    [Test]
    public void GenerateTaxonomicProfile_ClassOrderFamily_AreProfiled()
    {
        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(HomonymReads(HomonymTree()));

        Assert.Multiple(() =>
        {
            Assert.That(profile.ClassAbundance, Is.EquivalentTo(new Dictionary<string, double> { ["Bacilli"] = 0.75, ["Insecta"] = 0.25 }));
            Assert.That(profile.OrderAbundance, Is.EquivalentTo(new Dictionary<string, double> { ["Bacillales"] = 0.75, ["Phasmatodea"] = 0.25 }));
            Assert.That(profile.FamilyAbundance, Is.EquivalentTo(new Dictionary<string, double> { ["Bacillaceae"] = 0.75, ["Bacillidae"] = 0.25 }));
            Assert.That(profile.GenusAbundance["Bacillus"], Is.EqualTo(1.0), "name-keyed map sums homonyms");
        });
    }

    [Test]
    public void GenerateTaxonomicProfile_SameRankHomonyms_StaySeparateClades()
    {
        var tree = HomonymTree();
        var reads = HomonymReads(tree);

        var byLineage = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads).Clades.Where(c => c.Rank == "genus").ToList();
        var byId = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads, tree).Clades;

        Assert.Multiple(() =>
        {
            Assert.That(byLineage.Select(c => (c.Lineage, c.TaxonId, c.ReadCount, c.Abundance)), Is.EqualTo(new[]
            {
                ("k__Bacteria|p__Bacillota|c__Bacilli|o__Bacillales|f__Bacillaceae|g__Bacillus", (int?)null, 3, 0.75),
                ("k__Eukaryota|p__Arthropoda|c__Insecta|o__Phasmatodea|f__Bacillidae|g__Bacillus", (int?)null, 1, 0.25),
            }));
            Assert.That(byId.Where(c => c.Rank == "genus").Select(c => (c.TaxonId, c.ReadCount)),
                Is.EqualTo(new[] { ((int?)1386, 3), ((int?)55087, 1) }));
            Assert.That(byId.Where(c => c.Rank == "kingdom").Select(c => (c.TaxonId, c.Name)),
                Is.EqualTo(new[] { ((int?)2, "Bacteria"), ((int?)2759, "Eukaryota") }), "D-level outranks kingdom");
            Assert.That(byId.Where(c => c.Rank == "species").Select(c => (c.TaxonId, c.ReadCount)),
                Is.EqualTo(new[] { ((int?)1423, 2), ((int?)55088, 1) }));
        });
    }

    [Test]
    public void GenerateTaxonomicProfile_SpeciesDiversity_CountsHomonymousSpeciesSeparately()
    {
        var reads = new[]
        {
            CreateClassification("r1", "Bacteria", "P1", "G", "G s"),
            CreateClassification("r2", "Eukaryota", "P2", "G", "G s"),
        };

        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(reads);

        Assert.Multiple(() =>
        {
            Assert.That(profile.SpeciesAbundance["G s"], Is.EqualTo(1.0));
            Assert.That(profile.ShannonDiversity, Is.EqualTo(Math.Log(2)).Within(1e-15));
            Assert.That(profile.SimpsonDiversity, Is.EqualTo(0.5).Within(1e-15));
        });
    }

    [Test]
    public void GenerateTaxonomicProfile_TaxonMissingFromTaxonomy_Throws() =>
        Assert.Throws<KeyNotFoundException>(() => MetagenomicsAnalyzer.GenerateTaxonomicProfile(
            new[] { CreateClassification("r", "Bacteria") }, HomonymTree()));

    #endregion
}
