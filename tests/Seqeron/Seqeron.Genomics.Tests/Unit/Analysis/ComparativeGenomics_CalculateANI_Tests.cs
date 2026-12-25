// COMPGEN-ANI-001 — Average Nucleotide Identity (ANI), ANIb (Goris et al. 2007)
// Evidence: docs/Evidence/COMPGEN-ANI-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-ANI-001.md
// Source: Goris J et al. (2007) Int J Syst Evol Microbiol 57(1):81-91. DOI:10.1099/ijs.0.64483-0
//         pyani anib.py (fragmentation, blastn command line, filtering, mean of BLAST identity).
//
// Expected values are the output of NCBI BLAST+ 2.12.0 on exactly these sequences, run with pyani's command line
//   blastn -task blastn -xdrop_gap_final 150 -dust no -evalue 1e-15 -max_target_seqs 1
// and pyani's filter (identities/fragment > 0.3, (alnlen - gaps)/fragment >= 0.7, mean of identities/alnlen),
// NOT values read back from the implementation.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_CalculateANI_Tests
{
    private const double Tolerance = 1e-12;

    /// <summary>Linear congruential generator (x = 1103515245x + 12345 mod 2^31; base from bits 16-17).</summary>
    private static string Seq(int length, uint seed)
    {
        var chars = new char[length];
        uint x = seed;
        for (int i = 0; i < length; i++)
        {
            x = unchecked(x * 1103515245u + 12345u) & 0x7FFFFFFF;
            chars[i] = "ACGT"[(int)((x >> 16) & 3)];
        }

        return new string(chars);
    }

    /// <summary>Substitutes (A→C→G→T→A) every <paramref name="step"/>-th base, starting at step/2.</summary>
    private static string Sub(string s, int step)
    {
        var chars = s.ToCharArray();
        for (int i = step / 2; i < chars.Length; i += step)
            chars[i] = "CGTA"["ACGT".IndexOf(chars[i])];
        return new string(chars);
    }

    private static readonly string A = Seq(2040, 1);          // two 1020-nt fragments
    private static readonly string Unrelated = Seq(2040, 99);
    private static readonly string Frag = A[..1020];

    private static double Ani(string query, string reference, bool gapped = true) =>
        ComparativeGenomics.CalculateANI(query, reference, gapped: gapped);

    #region CalculateANI

    [Test]
    public void CalculateANI_IdenticalGenomes_ReturnsOne()
    {
        Assert.That(Ani(A, A), Is.EqualTo(1.0).Within(Tolerance));
    }

    // 51 substitutions per 1020-nt fragment: BLAST identity 969/1020 in both fragments.
    [Test]
    public void CalculateANI_FivePercentSubstitutions_ReturnsBlastIdentity()
    {
        Assert.That(Ani(Sub(A, 20), A), Is.EqualTo(0.95).Within(Tolerance));
    }

    // BLASTN searches both strands. The earlier forward-only placement missed the reverse complement.
    [Test]
    public void CalculateANI_ReverseComplementReference_ReturnsOne()
    {
        Assert.That(Ani(A, DnaSequence.GetReverseComplementString(A)), Is.EqualTo(1.0).Within(Tolerance));
    }

    // Random sequences have no significant hit (E <= 1e-15). The earlier best-offset placement always
    // "matched" above 30 % identity and reported ANI of about 0.3 for unrelated genomes.
    [Test]
    public void CalculateANI_UnrelatedGenomes_ReturnsZero()
    {
        Assert.That(Ani(A, Unrelated), Is.EqualTo(0.0));
    }

    // No shared 11-mer (a substitution every 8 nt): BLASTN -task blastn reports no hit.
    [Test]
    public void CalculateANI_NoSeed_ReturnsZero()
    {
        Assert.That(Ani(Sub(A, 8), A), Is.EqualTo(0.0));
    }

    // One inserted base in the reference: fragment 1 is 1020/1021, fragment 2 is 1020/1020.
    [Test]
    public void CalculateANI_InsertionInReference_IsRecoveredByGappedAlignment()
    {
        string reference = A[..500] + "G" + A[500..];
        Assert.That(Ani(A, reference), Is.EqualTo((1020.0 / 1021 + 1) / 2).Within(Tolerance));
    }

    // Three deleted bases: fragment 1 is 1017/1020. Ungapped BLASTN keeps only fragment 2 (fragment 1's
    // longest ungapped segment covers < 70 %).
    [Test]
    public void CalculateANI_DeletionInReference_GappedAndUngapped()
    {
        string reference = A[..500] + A[503..];
        Assert.Multiple(() =>
        {
            Assert.That(Ani(A, reference), Is.EqualTo((1017.0 / 1020 + 1) / 2).Within(Tolerance));
            Assert.That(Ani(A, reference, gapped: false), Is.EqualTo(1.0).Within(Tolerance));
        });
    }

    // A 36-letter exact match (raw score 72) of a 50-letter query at the -evalue 1e-15 boundary. BLAST+ 2.12.0
    // blastn -task blastn -ungapped -dust no lists it against the 3929-letter record (E = 9.77e-16) and not against the
    // 4129-letter one (E = 1.03e-15); the ungapped length adjustment uses beta = -2 for reward 2 / penalty -3.
    [TestCase(3929, 1.0)]
    [TestCase(4129, 0.0)]
    public void CalculateANI_UngappedEValueBoundary_AsBlastn(int referenceLength, double expected)
    {
        const string query = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCA";
        string reference = query[..36] + "C" + new string('G', referenceLength - 37);

        Assert.That(Ani(query, reference, gapped: false), Is.EqualTo(expected).Within(Tolerance));
    }

    // pyani keeps the trailing 500-nt remainder as a fragment: identities 1 and 475/500.
    [Test]
    public void CalculateANI_TrailingPartialFragment_IsAFragmentOfItsOwn()
    {
        string query = A[..1020] + Sub(A[1020..1520], 20);
        Assert.That(Ani(query, A), Is.EqualTo(0.975).Within(Tolerance));
    }

    // Identity is that of the BLAST match (816/816), not identities over the fragment length (0.8).
    [Test]
    public void CalculateANI_PartiallyAlignedFragment_AveragesBlastIdentity()
    {
        Assert.That(Ani(Frag, A[..816] + Seq(600, 5)), Is.EqualTo(1.0).Within(Tolerance));
    }

    // 612/1020 and 704/1020 aligned bases are below the 70 % alignable-region cut-off.
    [TestCase(612)]
    [TestCase(704)]
    public void CalculateANI_AlignableRegionBelowSeventyPercent_IsExcluded(int shared)
    {
        Assert.That(Ani(Frag, A[..shared] + Seq(600, 5)), Is.EqualTo(0.0));
    }

    // Ambiguous bases never match: 20 N in the reference give 1000/1020.
    [Test]
    public void CalculateANI_AmbiguousBasesDoNotMatch()
    {
        string reference = A[..400] + new string('N', 20) + A[420..];
        Assert.Multiple(() =>
        {
            Assert.That(Ani(Frag, reference), Is.EqualTo(1000.0 / 1020).Within(Tolerance));
            // The query with N instead of the reference.
            Assert.That(Ani(reference[..1020], A), Is.EqualTo(1000.0 / 1020).Within(Tolerance));
        });
    }

    // Fragment identity 952/1020 (< 0.95) is dropped from the mean when minIdentity = 0.95.
    [Test]
    public void CalculateANI_MinIdentity_ExcludesFragments()
    {
        string query = A[..1020] + Sub(A[1020..], 15);
        Assert.Multiple(() =>
        {
            Assert.That(Ani(query, A), Is.EqualTo((1 + 952.0 / 1020) / 2).Within(Tolerance));
            Assert.That(ComparativeGenomics.CalculateANI(query, A, minIdentity: 0.95),
                Is.EqualTo(1.0).Within(Tolerance));
        });
    }

    [Test]
    public void CalculateANI_CaseAndRnaAlphabet_AreNormalised()
    {
        string rna = A.Replace('T', 'U').ToLowerInvariant();
        Assert.That(Ani(rna, A), Is.EqualTo(1.0).Within(Tolerance));
    }

    // Multi-FASTA genomes: every record is fragmented on its own (700, 1020, 320 nt); hits
    // 672/700, 787/820, 307/320 by BLAST+ (reference record 1 is reverse-complemented).
    [Test]
    public void CalculateAniForContigs_FragmentsEveryRecord()
    {
        string b = Sub(A, 25);
        double ani = ComparativeGenomics.CalculateAniForContigs(
            [b[..700], b[700..]],
            [DnaSequence.GetReverseComplementString(A[900..]), A[..900]]);

        Assert.That(ani, Is.EqualTo((672.0 / 700 + 787.0 / 820 + 307.0 / 320) / 3).Within(Tolerance));
    }

    [Test]
    public void CalculateAniForContigs_NullOrEmptyRecords()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateAniForContigs(["", A], [A, ""]), Is.EqualTo(1.0));
            Assert.That(ComparativeGenomics.CalculateAniForContigs([A], []), Is.EqualTo(0.0));
            Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateAniForContigs(null!, [A]));
            Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateAniForContigs([A], null!));
        });
    }

    /// <summary>Deterministic point indels and substitutions (rates per 1000 bases).</summary>
    private static string Mutate(string s, uint x, int insert, int delete, int substitute)
    {
        var result = new System.Text.StringBuilder(s.Length);
        foreach (char c in s)
        {
            x = unchecked(x * 1103515245u + 12345u) & 0x7FFFFFFF;
            int r = (int)((x >> 16) % 1000);
            x = unchecked(x * 1103515245u + 12345u) & 0x7FFFFFFF;
            char inserted = "ACGT"[(int)((x >> 16) & 3)];
            if (r < insert)
                result.Append(inserted).Append(c);
            else if (r >= insert + delete + substitute)
                result.Append(c);
            else if (r >= insert + delete)
                result.Append("CGTA"["ACGT".IndexOf(c)]);
        }

        return result.ToString();
    }

    // Ten 1020-nt fragments against a diverged copy with many indels: the value depends on the gapped
    // alignments column by column (BLAST's X-drop traceback and its tie rules).
    [TestCase(3, 3, 100, 0.8957667333792984)]
    [TestCase(5, 5, 200, 0.7919990334543294)]
    [TestCase(20, 20, 20, 0.940123052180861)]
    public void CalculateANI_DivergedGenomeWithIndels_MatchesBlast(int insert, int delete, int substitute, double blast)
    {
        string genome = Seq(10200, 3);
        string other = Mutate(genome, 5, insert, delete, substitute);

        Assert.Multiple(() =>
        {
            Assert.That(Ani(genome, other), Is.EqualTo(blast).Within(Tolerance));
            // No ungapped segment spans 70 % of a fragment.
            Assert.That(Ani(genome, other, gapped: false), Is.EqualTo(0.0));
        });
    }

    // IUPAC codes: N scores -2 against any base, N-N is an identity, R against T is a mismatch.
    [Test]
    public void CalculateANI_IupacCodes_ScoreAsBlastn()
    {
        string query = A[..400] + new string('N', 10) + A[410..1020];
        string reference = A[..400] + "NNNNN" + A[405..700] + "R" + A[701..1020];

        Assert.That(Ani(query, reference), Is.EqualTo(1014.0 / 1020).Within(Tolerance));
    }

    [Test]
    public void CalculateANI_NullOrEmpty_ReturnsZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateANI(null!, A), Is.EqualTo(0.0));
            Assert.That(ComparativeGenomics.CalculateANI(A, null!), Is.EqualTo(0.0));
            Assert.That(ComparativeGenomics.CalculateANI("", A), Is.EqualTo(0.0));
            Assert.That(ComparativeGenomics.CalculateANI(A, ""), Is.EqualTo(0.0));
        });
    }

    [Test]
    public void CalculateANI_NonPositiveFragmentLength_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => ComparativeGenomics.CalculateANI(A, A, fragmentLength: 0));
    }

    [Test]
    public void CalculateANI_QueryTooShortToSeed_ReturnsZero()
    {
        Assert.That(ComparativeGenomics.CalculateANI("ACGTACGTAC", A), Is.EqualTo(0.0));
    }

    #endregion

    #region CalculateReciprocalAni

    // A -> B: the single fragment hits its exact copy (1.0). B -> A: fragments 1.0 and 969/1020.
    [Test]
    public void CalculateReciprocalAni_IsTheMeanOfBothDirections()
    {
        string a = Frag;
        string b = Frag + Sub(Frag, 20);
        Assert.Multiple(() =>
        {
            Assert.That(Ani(a, b), Is.EqualTo(1.0).Within(Tolerance));
            Assert.That(Ani(b, a), Is.EqualTo(0.975).Within(Tolerance));
            Assert.That(ComparativeGenomics.CalculateReciprocalAni(a, b), Is.EqualTo(0.9875).Within(Tolerance));
            Assert.That(ComparativeGenomics.CalculateReciprocalAni(b, a), Is.EqualTo(0.9875).Within(Tolerance));
        });
    }

    [Test]
    public void CalculateReciprocalAni_NullOrEmptyAndInvalidArguments()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateReciprocalAni(null!, A), Is.EqualTo(0.0));
            Assert.That(ComparativeGenomics.CalculateReciprocalAni(A, ""), Is.EqualTo(0.0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ComparativeGenomics.CalculateReciprocalAni(A, A, fragmentLength: 0));
        });
    }

    #endregion
}
