namespace Seqeron.Genomics.Alignment;

public static partial class AlignmentSignificance
{
    // ------------------------------------------------------------------ BLAST+ composition-based statistics and sum statistics (WP114)
    // Both entries only call the B10 engine classes (BlastProteinSearch -> BlastProteinExtension / BlastCompositionRedo /
    // BlastCompositionAdjustment, and BlastSumStatistics); there is no second copy of the statistics here.

    /// <summary>One HSP of a <see cref="BlastpSignificance"/> search.</summary>
    /// <param name="SubjectId">Subject identifier.</param>
    /// <param name="QueryStart">1-based first query residue.</param>
    /// <param name="QueryEnd">1-based last query residue.</param>
    /// <param name="SubjectStart">1-based first subject residue.</param>
    /// <param name="SubjectEnd">1-based last subject residue.</param>
    /// <param name="Score">Raw score as <c>blastp</c> prints it (after composition-based statistics: the realigned score).</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">E-value (Spouge finite-size correction, search space of the whole database).</param>
    /// <param name="Identities">Identical aligned pairs.</param>
    /// <param name="Positives">Positive-scoring aligned pairs.</param>
    /// <param name="Columns">Alignment length.</param>
    public sealed record BlastpHsp(string SubjectId, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Score,
        double BitScore, double EValue, int Identities, int Positives, int Columns);

    /// <summary>
    /// The score, bit score and E-value of every HSP that <c>blastp -comp_based_stats &lt;mode&gt;</c> (BLAST+ 2.12) reports for one query
    /// against a protein database, with the BLOSUM62 matrix and any of the NCBI BLOSUM62 gap-cost pairs. Mode 0 reproduces the
    /// <see cref="SpougeSignificance"/> values of the best local alignments; modes 1 - 3 realign every preliminary HSP with the composition-adjusted
    /// scaled matrix (<see cref="BlastCompositionAdjustment"/>), so the score itself changes. <c>-seg no -soft_masking false</c> is implied.
    /// </summary>
    /// <param name="query">Query protein.</param>
    /// <param name="database">Subject proteins (identifier, sequence); the database length is the sum of their lengths.</param>
    /// <param name="compositionBasedStatistics">0 none, 1 scale the matrix, 2 conditional adjustment (the blastp default), 3 unconditional adjustment.</param>
    /// <param name="eValue">Report threshold (<c>-evalue</c>).</param>
    /// <param name="gapExistence"><c>-gapopen</c> (BLOSUM62 table: 11 / 10 / 9 / 12 / 13 with extension 1, 11 / 10 / 9 / 8 / 7 / 6 with extension 2).</param>
    /// <param name="gapExtension"><c>-gapextend</c>.</param>
    public static IReadOnlyList<BlastpHsp> BlastpSignificance(string query, IReadOnlyList<(string Id, string Sequence)> database,
        int compositionBasedStatistics = 2, double eValue = 10.0, int gapExistence = 11, int gapExtension = 1)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        if (compositionBasedStatistics is < 0 or > 3)
            throw new ArgumentOutOfRangeException(nameof(compositionBasedStatistics), "comp_based_stats is 0, 1, 2 or 3.");
        if (!TryGappedProtein("BLOSUM62", gapExistence, gapExtension, out _))
            throw new ArgumentException($"No BLOSUM62 gapped statistics for gap costs {gapExistence}/{gapExtension}.", nameof(gapExistence));
        return BlastpSignificance(query, database, new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)compositionBasedStatistics,
            MaxEValue = eValue,
            GapOpen = gapExistence,
            GapExtend = gapExtension,
        });
    }

    /// <summary>
    /// <see cref="BlastpSignificance(string, IReadOnlyList{ValueTuple{string, string}}, int, double, int, int)"/> with every option of <c>blastp</c> that the engine models
    /// (<see cref="BlastProteinSearch.Options"/>): <c>-matrix</c> (BLOSUM45 / 50 / 62 / 80 / 90, PAM30 / 70 / 250), <c>-word_size</c>, <c>-threshold</c>, <c>-window_size</c>, <c>-xdrop_*</c>,
    /// <c>-ungapped</c>, <c>-dbsize</c>, <c>-searchsp</c>, <c>-seg</c>, <c>-soft_masking</c>, <c>-lcase_masking</c>, <c>-max_target_seqs</c>, <c>-max_hsps</c>. The coordinates of the result are 1-based, as <c>blastp</c> prints them. The query may carry lowercase letters
    /// (masked by <c>-lcase_masking</c>, otherwise read as upper case); X and the other ambiguity letters are scored by the matrix as BLAST+ does.
    /// </summary>
    public static IReadOnlyList<BlastpHsp> BlastpSignificance(string query, IReadOnlyList<(string Id, string Sequence)> database, BlastProteinSearch.Options options)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        if ((int)options.CompositionBasedStatistics is < 0 or > 3)
            throw new ArgumentOutOfRangeException(nameof(options), "comp_based_stats is 0, 1, 2 or 3.");
        return [.. BlastProteinSearch.Search(query, [.. database.Select(d => d.Sequence)], options).Select(h =>
            new BlastpHsp(database[h.SubjectIndex].Id, h.QueryStart + 1, h.QueryEnd + 1, h.SubjectStart + 1, h.SubjectEnd + 1, h.Score, h.BitScore, h.EValue,
                h.Identities, h.Positives, h.Columns))];
    }

    /// <summary>One HSP of a translated search (tblastn / blastx) offered to <see cref="SumStatistics"/>.</summary>
    /// <param name="QueryStart">0-based first query residue.</param>
    /// <param name="QueryEnd">0-based exclusive end of the query range.</param>
    /// <param name="SubjectStart">0-based first residue of the translated frame.</param>
    /// <param name="SubjectEnd">0-based exclusive end of the translated range.</param>
    /// <param name="Score">Raw score.</param>
    /// <param name="Frame">Translation frame (+1..+3, -1..-3).</param>
    public readonly record struct TranslatedHsp(int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Score, int Frame);

    /// <summary>The E-value of the set an HSP was linked into and the size of that set.</summary>
    /// <param name="EValue">Individual E-value (set size 1) or the sum-statistics E-value of the set.</param>
    /// <param name="SetSize">Number of HSPs in the set.</param>
    public readonly record struct LinkedSignificance(double EValue, int SetSize);

    /// <summary>
    /// The sum statistics of several HSPs of one subject (<c>tblastn -sum_stats true</c>, the tblastn default; blastp has no such option and
    /// reports every HSP on its own): the individual BLOSUM62 Spouge E-values (subject length divided by 3 a second time and by the gap decay
    /// divisor, as <c>BLAST_LinkHsps</c> does) and the greedy linking of consistent HSPs into sets whose combined E-value is lower
    /// (<see cref="BlastSumStatistics.LinkUnevenGap"/>). Individual E-values above <paramref name="preLinkEValue"/> are dropped before linking
    /// (E-value = +infinity, set size 0).
    /// </summary>
    /// <param name="hsps">HSPs of one subject nucleotide sequence, in any order.</param>
    /// <param name="queryLength">Query length in residues.</param>
    /// <param name="subjectNucleotides">Length of the subject nucleotide sequence.</param>
    /// <param name="databaseNucleotides">Total nucleotides of the database (its translated length is divided by 3).</param>
    /// <param name="databaseSequences">Number of subject sequences of the database.</param>
    /// <param name="gapExistence"><c>-gapopen</c> (BLOSUM62 table).</param>
    /// <param name="gapExtension"><c>-gapextend</c>.</param>
    /// <param name="preLinkEValue">Pre-link filter (tblastn uses the report threshold, at least 10).</param>
    public static LinkedSignificance[] SumStatistics(IReadOnlyList<TranslatedHsp> hsps, int queryLength, long subjectNucleotides, long databaseNucleotides,
        long databaseSequences = 1, int gapExistence = 11, int gapExtension = 1, double preLinkEValue = 10.0)
    {
        ArgumentNullException.ThrowIfNull(hsps);
        if (!TryGappedProtein("BLOSUM62", gapExistence, gapExtension, out _))
            throw new ArgumentException($"No BLOSUM62 gapped statistics for gap costs {gapExistence}/{gapExtension}.", nameof(gapExistence));
        var stats = BlastStatistics.GetBlosum62GappedParameters(gapExistence, gapExtension);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(gapExistence, gapExtension);
        long dbAa = Math.Max(databaseNucleotides / 3, 1);
        int lengthAdjustment = BlastStatistics.ComputeLengthAdjustment(stats, queryLength, dbAa, databaseSequences);
        long searchSpaceEff = (long)Math.Max(queryLength - lengthAdjustment, 1) * Math.Max(dbAa - databaseSequences * lengthAdjustment, 1);
        double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);

        static int FrameLength(long nucleotides, int frame) => (int)((nucleotides - (Math.Abs(frame) - 1)) / 3);

        var kept = new List<int>();
        for (int i = 0; i < hsps.Count; i++)
        {
            int len = Math.Max(FrameLength(subjectNucleotides, hsps[i].Frame) / 3, 1);
            if (BlastStatistics.SpougeEValue(hsps[i].Score, spouge, queryLength, len, dbAa) / decay <= preLinkEValue)
                kept.Add(i);
        }

        var result = new LinkedSignificance[hsps.Count];
        for (int i = 0; i < result.Length; i++)
            result[i] = new LinkedSignificance(double.PositiveInfinity, 0);
        if (kept.Count == 0)
            return result;

        // The traceback's stat_length is the translated length of the HSP processed last (lowest score, then the sort of the HSP list).
        int last = kept.OrderByDescending(i => hsps[i].Score).ThenBy(i => hsps[i].SubjectStart).ThenByDescending(i => hsps[i].SubjectEnd)
            .ThenBy(i => hsps[i].QueryStart).ThenByDescending(i => hsps[i].QueryEnd).Last();
        int statLength = FrameLength(subjectNucleotides, hsps[last].Frame);
        var linkable = new List<BlastSumStatistics.LinkableHsp>();
        foreach (int i in kept)
        {
            var h = hsps[i];
            double e = BlastStatistics.SpougeEValue(h.Score, spouge, queryLength, Math.Max(statLength / 3, 1), dbAa) / decay;
            linkable.Add(new BlastSumStatistics.LinkableHsp(h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, h.Frame, e));
        }
        var linked = BlastSumStatistics.LinkUnevenGap(linkable, stats.Lambda, Math.Log(stats.K), queryLength, statLength, lengthAdjustment, searchSpaceEff);
        for (int k = 0; k < kept.Count; k++)
            result[kept[k]] = new LinkedSignificance(linked[k].EValue, linked[k].Count);
        return result;
    }
}
