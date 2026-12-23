// VARIANT-INDEL-001 — Indel Detection
// Evidence: docs/Evidence/VARIANT-INDEL-001-Evidence.md
// TestSpec: tests/TestSpecs/VARIANT-INDEL-001.md
// Source: VCFv4.3 spec (samtools/hts-specs), REF field & §1.1 indel examples;
//         Tan A, Abecasis GR, Kang HM (2015). Bioinformatics 31(13):2202-2204, doi:10.1093/bioinformatics/btv112;
//         ericminikel/minimal_representation normalize.py (Tan et al. 2015 Algorithm 1).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class VariantCaller_FindIndels_Tests
{
    // Gap sentinel for the absent allele in the in-memory model (ASM-01).
    private const string Gap = "-";

    #region FindInsertions

    // M1 — VCF single-base insertion (REF=C, ALT=CA: ALT longer than REF); INV-03. Unique alignment.
    [Test]
    public void FindInsertions_SingleInsertedBase_ReturnsExactInsertion()
    {
        // ref "ATGCAT" vs query "ATGTCAT": a T is inserted after reference index 2 (between G and C).
        // The optimal global alignment ref "ATG-CAT" / qry "ATGTCAT" (6 matches, 1 gap) is unique,
        // so the indel position is deterministic.
        var reference = new DnaSequence("ATGCAT");
        var query = new DnaSequence("ATGTCAT");

        var insertions = VariantCaller.FindInsertions(reference, query).ToList();

        Assert.That(insertions, Has.Count.EqualTo(1),
            "One base present in the query but absent from the reference is exactly one insertion (VCFv4.3 insertion class).");
        Assert.Multiple(() =>
        {
            Assert.That(insertions[0].Type, Is.EqualTo(VariantType.Insertion),
                "A reference-gap column is an insertion in the query (VCFv4.3: insertion REF=C, ALT=CA).");
            Assert.That(insertions[0].ReferenceAllele, Is.EqualTo(Gap),
                "The reference has no base at an insertion column, so the in-memory reference allele is the gap sentinel (ASM-01).");
            Assert.That(insertions[0].AlternateAllele, Is.EqualTo("T"),
                "The inserted base is T; ALT is longer than REF for an insertion (VCFv4.3).");
            Assert.That(insertions[0].Position, Is.EqualTo(3),
                "After consuming reference ATG (indices 0-2), the insertion is reported at 0-based reference position 3 (ASM-02 unique alignment).");
        });
    }

    // M3 — FindInsertions filters to insertions only (no SNP, no deletion); INV-02.
    [Test]
    public void FindInsertions_InsertionAndSubstitutionInput_ReturnsInsertionsOnly()
    {
        // ref "ATGCATGC" vs query "ATGTCATGG": a T inserted after index 2 AND a substitution C->G near the end.
        var reference = new DnaSequence("ATGCATGC");
        var query = new DnaSequence("ATGTCATGG");

        var insertions = VariantCaller.FindInsertions(reference, query).ToList();

        Assert.That(insertions, Is.Not.Empty, "The input contains at least one insertion.");
        Assert.That(insertions.All(v => v.Type == VariantType.Insertion),
            "FindInsertions returns insertions only; SNPs and deletions are filtered out (insertion is a distinct VCF class, INV-02).");
    }

    // M5 — a contiguous inserted block is one insertion (VCFv4.3 §1.1: one allele per k-base indel); INV-05.
    [Test]
    public void FindInsertions_MultiBaseInsertion_ReturnsOneEvent()
    {
        // ref "ATGCAT" vs query "ATGTTCAT": "TT" inserted before reference index 3.
        var insertions = VariantCaller.FindInsertions(new DnaSequence("ATGCAT"), new DnaSequence("ATGTTCAT")).ToList();

        Assert.That(insertions, Is.EqualTo(new[] { new Variant(3, Gap, "TT", VariantType.Insertion, 3) }),
            "One inserted block of 2 bases is one insertion with a 2-base allele, not two records (INV-05).");
    }

    // M7 — identical sequences produce no insertions; INV-01.
    [Test]
    public void FindInsertions_IdenticalSequences_ReturnsEmpty()
    {
        var reference = new DnaSequence("ATGCATGC");
        var query = new DnaSequence("ATGCATGC");

        var insertions = VariantCaller.FindInsertions(reference, query).ToList();

        Assert.That(insertions, Is.Empty,
            "Identical sequences have no length-changing difference, so there are no insertions (VCFv4.3 indel class, INV-01).");
    }

    // S5 — a length-preserving substitution is not an insertion.
    [Test]
    public void FindInsertions_SubstitutionOnlyInput_ReturnsEmpty()
    {
        // Equal-length input differing only at index 3 (C->A): a substitution, not an indel.
        var reference = new DnaSequence("ATGCATGC");
        var query = new DnaSequence("ATGAATGC");

        var insertions = VariantCaller.FindInsertions(reference, query).ToList();

        Assert.That(insertions, Is.Empty,
            "A substitution preserves length and is a SNP, not an insertion (VCFv4.3 distinct classes).");
    }

    // S1 — null reference propagates ArgumentNullException from CallVariants.
    [Test]
    public void FindInsertions_NullReference_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(
            () => VariantCaller.FindInsertions(null!, new DnaSequence("ATGC")).ToList(),
            "A null reference is invalid input and must throw ArgumentNullException.");
    }

    // S2 — null query propagates ArgumentNullException from CallVariants.
    [Test]
    public void FindInsertions_NullQuery_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(
            () => VariantCaller.FindInsertions(new DnaSequence("ATGC"), null!).ToList(),
            "A null query is invalid input and must throw ArgumentNullException.");
    }

    #endregion

    #region FindDeletions

    // M2 — VCF single-base deletion (REF=TC, ALT=T: REF longer than ALT); INV-04. Unique alignment.
    [Test]
    public void FindDeletions_SingleDeletedBase_ReturnsExactDeletion()
    {
        // ref "ATGTCAT" vs query "ATGCAT": the T at reference index 3 is deleted.
        // Optimal alignment ref "ATGTCAT" / qry "ATG-CAT" (6 matches, 1 gap) is unique.
        var reference = new DnaSequence("ATGTCAT");
        var query = new DnaSequence("ATGCAT");

        var deletions = VariantCaller.FindDeletions(reference, query).ToList();

        Assert.That(deletions, Has.Count.EqualTo(1),
            "One reference base absent from the query is exactly one deletion (VCFv4.3 deletion class).");
        Assert.Multiple(() =>
        {
            Assert.That(deletions[0].Type, Is.EqualTo(VariantType.Deletion),
                "A query-gap column is a deletion in the query (VCFv4.3: deletion REF=TC, ALT=T).");
            Assert.That(deletions[0].ReferenceAllele, Is.EqualTo("T"),
                "The deleted reference base is T; REF is longer than ALT for a deletion (VCFv4.3).");
            Assert.That(deletions[0].AlternateAllele, Is.EqualTo(Gap),
                "The query has no base at a deletion column, so the in-memory alternate allele is the gap sentinel (ASM-01).");
            Assert.That(deletions[0].Position, Is.EqualTo(3),
                "After consuming reference ATG (indices 0-2), the deletion is reported at 0-based reference position 3 (ASM-02 unique alignment).");
        });
    }

    // M4 — FindDeletions filters to deletions only (no SNP, no insertion); INV-02.
    [Test]
    public void FindDeletions_DeletionAndSubstitutionInput_ReturnsDeletionsOnly()
    {
        // ref "ATGTCATGC" vs query "ATGCATGG": the T at index 3 deleted AND a substitution C->G near the end.
        var reference = new DnaSequence("ATGTCATGC");
        var query = new DnaSequence("ATGCATGG");

        var deletions = VariantCaller.FindDeletions(reference, query).ToList();

        Assert.That(deletions, Is.Not.Empty, "The input contains at least one deletion.");
        Assert.That(deletions.All(v => v.Type == VariantType.Deletion),
            "FindDeletions returns deletions only; SNPs and insertions are filtered out (deletion is a distinct VCF class, INV-02).");
    }

    // M6 — a contiguous deleted block is one deletion (VCFv4.3 §1.1 "a deletion of 2 bases (TC)"); INV-05.
    [Test]
    public void FindDeletions_MultiBaseDeletion_ReturnsOneEvent()
    {
        var deletions = VariantCaller.FindDeletions(new DnaSequence("ATGTTCAT"), new DnaSequence("ATGCAT")).ToList();

        Assert.That(deletions, Is.EqualTo(new[] { new Variant(3, "TT", Gap, VariantType.Deletion, 3) }),
            "Two adjacent deleted reference bases are one deletion event.");
    }

    // M9 — linear gap = mismatch scoring scattered this 3-bp deletion into "--T-"; with affine gaps it is
    // one event. Oracle: bcftools norm (pysam) keeps POS=14 REF=TGTC ALT=T, i.e. it is left-aligned.
    [Test]
    public void FindDeletions_ThreeBaseDeletion_IsNotScattered()
    {
        var reference = new DnaSequence("GTGACCGCGTCGATGTCAAACCCCGGGGGG");
        var query = new DnaSequence("GTGACCGCGTCGATAAACCCCGGGGGG");

        var variants = VariantCaller.CallVariants(reference, query).ToList();

        Assert.That(variants, Is.EqualTo(new[] { new Variant(14, "GTC", Gap, VariantType.Deletion, 14) }));
    }

    // M8 — identical sequences produce no deletions; INV-01.
    [Test]
    public void FindDeletions_IdenticalSequences_ReturnsEmpty()
    {
        var reference = new DnaSequence("ATGCATGC");
        var query = new DnaSequence("ATGCATGC");

        var deletions = VariantCaller.FindDeletions(reference, query).ToList();

        Assert.That(deletions, Is.Empty,
            "Identical sequences have no length-changing difference, so there are no deletions (VCFv4.3 indel class, INV-01).");
    }

    // S6 — a length-preserving substitution is not a deletion.
    [Test]
    public void FindDeletions_SubstitutionOnlyInput_ReturnsEmpty()
    {
        var reference = new DnaSequence("ATGCATGC");
        var query = new DnaSequence("ATGAATGC");

        var deletions = VariantCaller.FindDeletions(reference, query).ToList();

        Assert.That(deletions, Is.Empty,
            "A substitution preserves length and is a SNP, not a deletion (VCFv4.3 distinct classes).");
    }

    // S3 — null reference propagates ArgumentNullException from CallVariants.
    [Test]
    public void FindDeletions_NullReference_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(
            () => VariantCaller.FindDeletions(null!, new DnaSequence("ATGC")).ToList(),
            "A null reference is invalid input and must throw ArgumentNullException.");
    }

    // S4 — null query propagates ArgumentNullException from CallVariants.
    [Test]
    public void FindDeletions_NullQuery_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(
            () => VariantCaller.FindDeletions(new DnaSequence("ATGC"), null!).ToList(),
            "A null query is invalid input and must throw ArgumentNullException.");
    }

    #endregion

    #region FindIndels (delegate)

    // S7 — delegate smoke test: union of insertions and deletions, no SNPs.
    [Test]
    public void FindIndels_InsertionAndDeletionInput_ReturnsBothTypes()
    {
        // ref "ATGTCATGCAT" vs query "ATGCATGTCAT": one deletion (T at index 3) and one insertion (T) downstream,
        // constructed so the alignment yields both an insertion and a deletion column.
        var reference = new DnaSequence("ATGTCATGCAT");
        var query = new DnaSequence("ATGCATGTCAT");

        var indels = VariantCaller.FindIndels(reference, query).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(indels.All(v => v.Type == VariantType.Insertion || v.Type == VariantType.Deletion),
                "FindIndels returns only insertions and deletions (no SNPs).");
            Assert.That(indels.Any(v => v.Type == VariantType.Insertion), "At least one insertion is reported.");
            Assert.That(indels.Any(v => v.Type == VariantType.Deletion), "At least one deletion is reported.");
        });
    }

    #endregion

    #region Property-based (O(n*m) invariant)

    // C1 — property: a contiguous block of k inserted bases is one insertion of length k (INV-05, INV-06).
    [Test]
    public void FindInsertions_ContiguousBlock_AlleleLengthEqualsBlockLength()
    {
        var reference = new DnaSequence("ATGCAT");

        var insertions = VariantCaller.FindInsertions(reference, new DnaSequence("ATGTTTCAT")).ToList();

        Assert.That(insertions, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(insertions[0].AlternateAllele, Is.EqualTo("TTT"), "The allele holds the whole inserted block.");
            Assert.That(insertions[0].Position, Is.InRange(0, reference.Length), "INV-06.");
        });
    }

    #endregion
    #region Events, effects and VCF output

    // Events are counted per record, as bcftools stats does; 3-bp in-frame vs frameshift per
    // Sequence Ontology SO:0001589 / SO:0001821 / SO:0001822.
    [TestCase("ATGGCCGCCTAA", "ATGGCCTAA", VariantEffect.InframeDeletion)]
    [TestCase("ATGGCCTAA", "ATGGCCGCCTAA", VariantEffect.InframeInsertion)]
    [TestCase("ATGGCCGCCTAA", "ATGGCCGCTAA", VariantEffect.Frameshift)]
    public void AnnotateVariants_CodingIndel_ClassifiedByNetLength(string reference, string query, VariantEffect expected)
    {
        var annotated = VariantCaller
            .AnnotateVariants(new DnaSequence(reference), new DnaSequence(query), isCodingSequence: true)
            .ToList();

        Assert.That(annotated.Select(a => a.Effect), Is.EqualTo(new[] { expected }));
    }

    [Test]
    public void CalculateStatistics_MultiBaseIndel_CountsOneRecord()
    {
        var stats = VariantCaller.CalculateStatistics(new DnaSequence("ATGCAT"), new DnaSequence("ATGTTTCAT"));

        Assert.Multiple(() =>
        {
            Assert.That(stats.Insertions, Is.EqualTo(1), "bcftools stats counts one indel record.");
            Assert.That(stats.TotalVariants, Is.EqualTo(1));
        });
    }

    [Test]
    public void CallVariants_CustomScoring_IsUsed()
    {
        // With gaps as cheap as a mismatch the adjacent swap AC->CA is an indel pair; the default
        // (GATK NEW_SW_PARAMETERS) reports two substitutions.
        var reference = new DnaSequence("GGTTACGGTT");
        var query = new DnaSequence("GGTTCAGGTT");

        var defaults = VariantCaller.CallVariants(reference, query).ToList();
        var cheapGaps = VariantCaller.CallVariants(reference, query, new ScoringMatrix(1, -1, 0, -1)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(defaults.Select(v => v.Type), Is.EqualTo(new[] { VariantType.SNP, VariantType.SNP }));
            Assert.That(cheapGaps.Any(v => v.Type != VariantType.SNP), Is.True);
        });
    }

    // VCF spec REF field: an indel carries the base before the event, or the base after it at position 1;
    // records sharing a REF base are one allele (GATK EventMap.makeCompoundEvents). Each expected record
    // was checked with `bcftools norm --check-ref e` (unchanged by it).
    [TestCase("ATGCAT", 3, "-", "T", "3\t.\tG\tGT")]
    [TestCase("ATGTCAT", 3, "T", "-", "3\t.\tGT\tG")]
    [TestCase("ATGCAT", 0, "-", "GG", "1\t.\tA\tGGA")]
    [TestCase("ATGCAT", 0, "AT", "-", "1\t.\tATG\tG")]
    public void ToVcfLines_WithReference_PadsIndel(string reference, int position, string refAllele, string altAllele, string expected)
    {
        var type = refAllele == Gap ? VariantType.Insertion : VariantType.Deletion;

        var record = VariantCaller
            .ToVcfLines(new[] { new Variant(position, refAllele, altAllele, type, 0) }, new DnaSequence(reference))
            .Last();

        Assert.That(record, Is.EqualTo($"chr1\t{expected}\t.\t.\t.\tGT\t1"));
    }

    [Test]
    public void ToVcfLines_SnpOnPaddingBase_IsCombinedWithIndel()
    {
        // ref ATGCAT: G(2)->A plus T inserted before index 3 => one record REF=G ALT=AT.
        var variants = new[]
        {
            new Variant(2, "G", "A", VariantType.SNP, 2),
            new Variant(3, Gap, "T", VariantType.Insertion, 3),
        };

        var records = VariantCaller.ToVcfLines(variants, new DnaSequence("ATGCAT")).Where(l => l[0] != '#').ToList();

        Assert.That(records, Is.EqualTo(new[] { "chr1\t3\t.\tG\tAT\t.\t.\t.\tGT\t1" }));
    }

    // Tan et al. (2015) parsimony: deleting GT and inserting GAA at the same place is the allele T>AA.
    [Test]
    public void ToVcfLines_CombinedDeletionAndInsertion_IsParsimonious()
    {
        var variants = new[]
        {
            new Variant(2, "GT", Gap, VariantType.Deletion, 2),
            new Variant(4, Gap, "GAA", VariantType.Insertion, 2),
        };

        var record = VariantCaller.ToVcfLines(variants, new DnaSequence("ACGTACGT")).Last();

        Assert.That(record, Is.EqualTo("chr1\t4\t.\tT\tAA\t.\t.\t.\tGT\t1"));
    }

    [Test]
    public void ToVcfLines_IndelWithoutReference_Throws()
    {
        var insertion = new[] { new Variant(3, Gap, "T", VariantType.Insertion, 3) };

        Assert.Throws<ArgumentException>(() => VariantCaller.ToVcfLines(insertion).ToList(),
            "REF '.' is not valid VCF (bcftools rejects it); the padding base needs the reference.");
    }

    [Test]
    public void ToVcfLines_ReferenceMismatch_Throws()
    {
        var deletion = new[] { new Variant(3, "A", Gap, VariantType.Deletion, 3) };

        Assert.Throws<ArgumentException>(
            () => VariantCaller.ToVcfLines(deletion, new DnaSequence("ATGCAT")).ToList());
    }

    #endregion

}
