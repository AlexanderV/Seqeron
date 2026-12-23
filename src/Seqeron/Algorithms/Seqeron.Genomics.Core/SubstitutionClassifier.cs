namespace Seqeron.Genomics.Core;

/// <summary>Class of a single-base substitution.</summary>
public enum SubstitutionClass
{
    /// <summary>Not a transition or transversion: identical bases, or a base other than A/C/G/T.</summary>
    Other,

    /// <summary>Purine to purine (A-G) or pyrimidine to pyrimidine (C-T).</summary>
    Transition,

    /// <summary>Purine to pyrimidine or pyrimidine to purine.</summary>
    Transversion
}

/// <summary>
/// Canonical transition/transversion classifier. Follows <c>bcftools stats</c> (vcfstats.c,
/// <c>do_snp_stats</c>): only the unambiguous bases A, C, G and T (either case) take part; a
/// substitution involving N or another symbol, or a base replaced by itself, is neither.
/// </summary>
public static class SubstitutionClassifier
{
    /// <summary>Classifies the substitution of <paramref name="refBase"/> by <paramref name="altBase"/>.</summary>
    public static SubstitutionClass Classify(char refBase, char altBase)
    {
        int r = ToIndex(refBase);
        int a = ToIndex(altBase);
        if (r < 0 || a < 0 || r == a)
            return SubstitutionClass.Other;

        // A=0, C=1, G=2, T=3: transitions are exactly the pairs two apart.
        return Math.Abs(r - a) == 2 ? SubstitutionClass.Transition : SubstitutionClass.Transversion;
    }

    private static int ToIndex(char c) => c switch
    {
        'A' or 'a' => 0,
        'C' or 'c' => 1,
        'G' or 'g' => 2,
        'T' or 't' => 3,
        _ => -1
    };
}
