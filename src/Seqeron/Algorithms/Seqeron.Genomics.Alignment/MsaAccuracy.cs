namespace Seqeron.Genomics.Alignment;

// B09 WP116 (R15-16): accuracy of a multiple sequence alignment against a reference alignment of the same sequences - an independent implementation of the published definitions
// (sum-of-pairs score / Q score, modeler score, SPFN / SPFP, total-column score, the compression factor of FastSP). No program code is derived from any of the reference programs; the numbers are
// checked against hand-computed cases, MUSCLE 5.1 (-qscore) and, through the hand-off package, FastSP 1.7.1.

/// <summary>Options of <see cref="MsaAccuracy.Compare"/>.</summary>
public sealed record MsaAccuracyOptions
{
    /// <summary>Lower-case letters of the test (estimated) alignment are aligned to nothing (FastSP <c>-ml</c>; the insert states of A2M / HMM alignments). By default case is ignored.</summary>
    public bool TestLowercaseUnaligned { get; init; }

    /// <summary>Lower-case letters of the reference alignment are aligned to nothing (FastSP <c>-mlr</c>; the convention of qscore and MUSCLE for unreliable regions of a reference). By default case is ignored.</summary>
    public bool ReferenceLowercaseUnaligned { get; init; }
}

/// <summary>The comparison of a test alignment with a reference alignment (<see cref="MsaAccuracy.Compare"/>). A "homology" is an unordered pair of residues of two sequences placed in one column.</summary>
public sealed record MsaAccuracyResult
{
    /// <summary>Number of sequences.</summary>
    public required int SequenceCount { get; init; }

    /// <summary>Columns of the reference alignment.</summary>
    public required int ReferenceLength { get; init; }

    /// <summary>Columns of the test alignment.</summary>
    public required int TestLength { get; init; }

    /// <summary>Residue pairs aligned in both alignments.</summary>
    public required long SharedHomologies { get; init; }

    /// <summary>Residue pairs aligned in the reference alignment.</summary>
    public required long ReferenceHomologies { get; init; }

    /// <summary>Residue pairs aligned in the test alignment.</summary>
    public required long TestHomologies { get; init; }

    /// <summary>Reference columns with at least two aligned residues (the denominator of the column scores).</summary>
    public required long ReferenceAlignedColumns { get; init; }

    /// <summary>Test columns with at least two aligned residues.</summary>
    public required long TestAlignedColumns { get; init; }

    /// <summary>Reference columns with exactly one aligned residue.</summary>
    public required long ReferenceSingletonColumns { get; init; }

    /// <summary>Test columns with exactly one aligned residue.</summary>
    public required long TestSingletonColumns { get; init; }

    /// <summary>Residues of the reference treated as unaligned (lower case with <see cref="MsaAccuracyOptions.ReferenceLowercaseUnaligned"/>).</summary>
    public required long ReferenceUnalignedResidues { get; init; }

    /// <summary>Residues of the test treated as unaligned (lower case with <see cref="MsaAccuracyOptions.TestLowercaseUnaligned"/>).</summary>
    public required long TestUnalignedResidues { get; init; }

    /// <summary>Aligned reference columns whose residues are all in one column of the test alignment (which may hold further residues).</summary>
    public required long CorrectColumns { get; init; }

    /// <summary>Aligned reference columns that appear in the test alignment as a column with exactly the same residues.</summary>
    public required long ExactlyCorrectColumns { get; init; }

    /// <summary>Sum-of-pairs score = Q score (Edgar 2004) = FastSP SP-Score: <see cref="SharedHomologies"/> / <see cref="ReferenceHomologies"/> (NaN when the reference aligns nothing).</summary>
    public double SumOfPairs => Ratio(SharedHomologies, ReferenceHomologies);

    /// <summary>Modeler score (Sauder et al. 2000): <see cref="SharedHomologies"/> / <see cref="TestHomologies"/>.</summary>
    public double Modeler => Ratio(SharedHomologies, TestHomologies);

    /// <summary>SP false-negative rate (Mirarab &amp; Warnow 2011): 1 - <see cref="SumOfPairs"/>.</summary>
    public double Spfn => 1 - SumOfPairs;

    /// <summary>SP false-positive rate: 1 - <see cref="Modeler"/>.</summary>
    public double Spfp => 1 - Modeler;

    /// <summary>Total-column score of BAliBASE, qscore and MUSCLE: <see cref="CorrectColumns"/> / <see cref="ReferenceAlignedColumns"/>.</summary>
    public double TotalColumn => Ratio(CorrectColumns, ReferenceAlignedColumns);

    /// <summary>TC score of FastSP: <see cref="ExactlyCorrectColumns"/> / <see cref="ReferenceAlignedColumns"/>.</summary>
    public double ExactTotalColumn => Ratio(ExactlyCorrectColumns, ReferenceAlignedColumns);

    /// <summary>FastSP "Compression (naive)": <see cref="TestLength"/> / <see cref="ReferenceLength"/>.</summary>
    public double CompressionNaive => Ratio(TestLength, ReferenceLength);

    /// <summary>FastSP "Compression": the column ratio with every unaligned residue counted as a column of its own (aligned + singleton columns + unaligned residues).</summary>
    public double Compression => Ratio(TestAlignedColumns + TestSingletonColumns + TestUnalignedResidues, ReferenceAlignedColumns + ReferenceSingletonColumns + ReferenceUnalignedResidues);

    private static double Ratio(long numerator, long denominator) => denominator == 0 ? double.NaN : (double)numerator / denominator;
}

/// <summary>Accuracy of a multiple sequence alignment against a reference alignment of the same sequences: SP / Q, modeler, SPFN, SPFP, the column scores and the compression factor.</summary>
public static class MsaAccuracy
{
    private const string GapCharacters = "-.~?";

    /// <summary>
    /// Compares the alignment <paramref name="testRows"/> with the reference alignment <paramref name="referenceRows"/>. Gap characters are <c>-</c>, <c>.</c>, <c>~</c> and <c>?</c>; every other non-blank character is a
    /// residue. Both alignments must hold the same sequences (the residues of a sequence compare without case); sequences are paired by name when both name lists are given, else by position.
    /// </summary>
    /// <param name="referenceRows">Rows of the reference alignment (equal length).</param>
    /// <param name="testRows">Rows of the alignment to evaluate (equal length).</param>
    /// <param name="referenceNames">Names of the reference rows (unique); give both name lists or neither.</param>
    /// <param name="testNames">Names of the test rows (unique).</param>
    /// <param name="options">Treatment of lower-case letters.</param>
    /// <param name="cancellationToken">Cancels the computation.</param>
    /// <returns>Counts and scores.</returns>
    /// <exception cref="ArgumentException">No sequences, rows of unequal length, different sets of sequences, or a sequence whose residues differ between the alignments.</exception>
    public static MsaAccuracyResult Compare(IReadOnlyList<string> referenceRows, IReadOnlyList<string> testRows, IReadOnlyList<string>? referenceNames = null, IReadOnlyList<string>? testNames = null, MsaAccuracyOptions? options = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(referenceRows);
        ArgumentNullException.ThrowIfNull(testRows);
        options ??= new MsaAccuracyOptions();
        int n = referenceRows.Count;
        if (n == 0)
            throw new ArgumentException("The reference alignment has no sequences.", nameof(referenceRows));
        if (testRows.Count != n)
            throw new ArgumentException($"The reference alignment has {n} sequences and the test alignment has {testRows.Count}.", nameof(testRows));
        int length = CheckRows(referenceRows, nameof(referenceRows));
        int testLength = CheckRows(testRows, nameof(testRows));
        int[] pairing = Pair(n, referenceNames, testNames);

        // test side: the column of every residue (-1 = unaligned) and the number of aligned residues of every column
        var testColumn = new int[n][];
        var testCount = new int[testLength];
        long testUnaligned = 0;
        for (int i = 0; i < n; i++)
        {
            string row = testRows[pairing[i]];
            var columns = new List<int>(testLength);
            for (int c = 0; c < testLength; c++)
            {
                char ch = row[c];
                if (IsGap(ch))
                    continue;
                if (options.TestLowercaseUnaligned && char.IsAsciiLetterLower(ch))
                {
                    testUnaligned++;
                    columns.Add(-1);
                }
                else
                {
                    testCount[c]++;
                    columns.Add(c);
                }
            }

            testColumn[i] = [.. columns];
            CheckSameResidues(referenceRows[i], row, referenceNames?[i] ?? $"#{i + 1}");
        }

        long testHomologies = 0, testAligned = 0, testSingletons = 0;
        foreach (int count in testCount)
        {
            testHomologies += Choose2(count);
            if (count == 1)
                testSingletons++;
            else if (count > 1)
                testAligned++;
        }

        long shared = 0, referenceHomologies = 0, referenceAligned = 0, referenceSingletons = 0, referenceUnaligned = 0, correct = 0, exact = 0;
        var cursor = new int[n];
        var hits = new int[testLength];
        var touched = new List<int>(n);
        for (int c = 0; c < length; c++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            int aligned = 0;
            for (int i = 0; i < n; i++)
            {
                char ch = referenceRows[i][c];
                if (IsGap(ch))
                    continue;
                int residue = cursor[i]++;
                if (options.ReferenceLowercaseUnaligned && char.IsAsciiLetterLower(ch))
                {
                    referenceUnaligned++;
                    continue;
                }

                aligned++;
                int t = testColumn[i][residue];
                if (t >= 0 && hits[t]++ == 0)
                    touched.Add(t);
            }

            foreach (int t in touched)
                shared += Choose2(hits[t]);
            referenceHomologies += Choose2(aligned);
            if (aligned == 1)
            {
                referenceSingletons++;
            }
            else if (aligned > 1)
            {
                referenceAligned++;
                if (touched.Count == 1 && hits[touched[0]] == aligned)
                {
                    correct++;
                    if (testCount[touched[0]] == aligned)
                        exact++;
                }
            }

            foreach (int t in touched)
                hits[t] = 0;
            touched.Clear();
        }

        return new MsaAccuracyResult
        {
            SequenceCount = n, ReferenceLength = length, TestLength = testLength, SharedHomologies = shared, ReferenceHomologies = referenceHomologies, TestHomologies = testHomologies,
            ReferenceAlignedColumns = referenceAligned, TestAlignedColumns = testAligned, ReferenceSingletonColumns = referenceSingletons, TestSingletonColumns = testSingletons,
            ReferenceUnalignedResidues = referenceUnaligned, TestUnalignedResidues = testUnaligned, CorrectColumns = correct, ExactlyCorrectColumns = exact,
        };
    }

    private static bool IsGap(char c) => GapCharacters.Contains(c);

    private static long Choose2(long k) => k * (k - 1) / 2;

    private static int CheckRows(IReadOnlyList<string> rows, string parameter)
    {
        int length = rows[0]?.Length ?? throw new ArgumentException("A row is null.", parameter);
        foreach (string row in rows)
        {
            if (row is null)
                throw new ArgumentException("A row is null.", parameter);
            if (row.Length != length)
                throw new ArgumentException("The rows of an alignment must have equal length.", parameter);
            if (row.Any(c => char.IsWhiteSpace(c) || char.IsControl(c)))
                throw new ArgumentException("A row holds white space or control characters.", parameter);
        }

        return length;
    }

    private static int[] Pair(int n, IReadOnlyList<string>? referenceNames, IReadOnlyList<string>? testNames)
    {
        var pairing = new int[n];
        if (referenceNames is null && testNames is null)
        {
            for (int i = 0; i < n; i++)
                pairing[i] = i;
            return pairing;
        }

        if (referenceNames is null || testNames is null)
            throw new ArgumentException("Give the names of both alignments or of neither.", referenceNames is null ? nameof(referenceNames) : nameof(testNames));
        if (referenceNames.Count != n || testNames.Count != n)
            throw new ArgumentException("A name list does not have one name per row.", referenceNames.Count != n ? nameof(referenceNames) : nameof(testNames));
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < n; i++)
        {
            if (!index.TryAdd(testNames[i] ?? throw new ArgumentException("A name is null.", nameof(testNames)), i))
                throw new ArgumentException($"Duplicate sequence name '{testNames[i]}' in the test alignment.", nameof(testNames));
        }

        var seen = new HashSet<string>(StringComparer.Ordinal);
        for (int i = 0; i < n; i++)
        {
            string name = referenceNames[i] ?? throw new ArgumentException("A name is null.", nameof(referenceNames));
            if (!seen.Add(name))
                throw new ArgumentException($"Duplicate sequence name '{name}' in the reference alignment.", nameof(referenceNames));
            if (!index.TryGetValue(name, out pairing[i]))
                throw new ArgumentException($"Sequence '{name}' of the reference alignment is not in the test alignment.", nameof(testNames));
        }

        return pairing;
    }

    private static void CheckSameResidues(string reference, string test, string name)
    {
        int j = 0;
        foreach (char c in reference)
        {
            if (IsGap(c))
                continue;
            while (j < test.Length && IsGap(test[j]))
                j++;
            if (j == test.Length || char.ToUpperInvariant(test[j]) != char.ToUpperInvariant(c))
                throw new ArgumentException($"The residues of sequence '{name}' differ between the two alignments.");
            j++;
        }

        while (j < test.Length && IsGap(test[j]))
            j++;
        if (j != test.Length)
            throw new ArgumentException($"The residues of sequence '{name}' differ between the two alignments.");
    }
}
