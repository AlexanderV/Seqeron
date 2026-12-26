using System.Globalization;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// SIFT / SIFT 4G score of an amino-acid substitution from a caller-supplied alignment of homologous proteins.
//
// Algorithm: Ng & Henikoff 2003 (Nucleic Acids Res. 31:3812, "SIFT: predicting amino acid changes that affect protein
// function"; read: PMC168916 -- score < 0.05 is deleterious; alignment of related proteins to the query) as
// implemented by SIFT 4G (Vaser et al. 2016, Nat. Protoc. 11:1; github.com/rvaser/sift4g @ 8fd9f40, files
// sift4g/src/sift_scores.cpp, sift_prediction.cpp, select_alignments.cpp, constants.hpp, which were READ and run, GPL-3.0).
// The code below is written from that reading, not copied; the numeric data tables (13-component Dirichlet mixture
// "merge-opt.13comp" of Sjolander et al. 1996, background amino-acid frequencies, SIFT's amino-acid rank matrix
// default.rank) are the values of constants.hpp, and are therefore GPL-3.0-derived data -- flagged for the owner.
// What is NOT here: the homolog search (SWSharp database search, E-value filter) that produces the alignment.
// Reference: sift4g binary built from that commit and sift_scores.cpp compiled unmodified against a driver, see B21.md F74.
public static partial class VariantAnnotator
{
    /// <summary>SIFT's threshold: a substitution with a score below it is predicted deleterious (Ng &amp; Henikoff 2003).</summary>
    public const double SiftDeleteriousThreshold = 0.05;

    /// <summary>sift4g <c>ADEQUATE_SEQ_INFO</c>: a median sequence information below it marks a diverse alignment.</summary>
    public const double SiftAdequateSequenceInformation = 3.25;

    /// <summary>sift4g <c>kMaxSequences</c> - 1: at most this many homologs are used (the first ones, closest first).</summary>
    public const int SiftMaxHomologs = 399;

    private const string SiftResidues = "ACDEFGHIKLMNPQRSTVWY";
    private const double Log2Of20 = 4.321928095; // sift4g kLog_2_20

    // Data tables of sift4g constants.hpp, reordered to the 20 residues of SiftResidues.
    private static readonly double[] SiftMixtureWeights = { 0.10935200, 0.08624370, 0.09149870, 0.08177380, 0.07078570, 0.04727980, 0.06654990, 0.10472800, 0.09536710, 0.05250920, 0.03843090, 0.09601160, 0.05946920 };
    private static readonly double[] SiftMixtureAlphaTotals = { 1.30226000, 1.81388000, 1.70395000, 2.11182000, 4.96847000, 3.33809000, 2.19222000, 0.05904830, 0.08441720, 2.10287000, 1.10699000, 7.12351000, 2.18943000 };
    private static readonly double[] SiftBackgroundFrequencies = { 0.07587, 0.01666, 0.05287, 0.06377, 0.04096, 0.06847, 0.02246, 0.05817, 0.05957, 0.09427, 0.02376, 0.04456, 0.04906, 0.03976, 0.05166, 0.07127, 0.05677, 0.06587, 0.01236, 0.03186 };
    private static readonly double[][] SiftMixtureAlpha =
    {
        new[] { 0.388746, 0.0367385, 0.026518, 0.0322076, 0.0137612, 0.206244, 0.0059514, 0.0158113, 0.0351076, 0.0350778, 0.0164858, 0.0224268, 0.0917171, 0.0241792, 0.0253054, 0.187681, 0.0626166, 0.0602319, 0.00498456, 0.0104666 },
        new[] { 0.0517631, 0.0133196, 0.00631385, 0.0132966, 0.141159, 0.0103533, 0.0104886, 0.264004, 0.0177537, 0.807661, 0.175596, 0.0127646, 0.0220077, 0.0271782, 0.0177749, 0.0144998, 0.0299289, 0.143995, 0.016497, 0.0175224 },
        new[] { 0.0610492, 0.0148718, 0.315694, 0.0908927, 0.012609, 0.222958, 0.0672017, 0.006044, 0.0877828, 0.0135798, 0.00485097, 0.368744, 0.0498296, 0.0588252, 0.044453, 0.168811, 0.0652581, 0.010088, 0.00652446, 0.0338823 },
        new[] { 0.0796662, 0.00761021, 0.0136208, 0.110994, 0.0165387, 0.0563167, 0.0713015, 0.0341013, 0.564383, 0.0808963, 0.0267238, 0.077247, 0.0627218, 0.18985, 0.475607, 0.0651016, 0.0855045, 0.0452026, 0.0125425, 0.0358879 },
        new[] { 0.317696, 0.110939, 0.128582, 0.170879, 0.441344, 0.206556, 0.339981, 0.246824, 0.181928, 0.407255, 0.138334, 0.192446, 0.127958, 0.183911, 0.217794, 0.251084, 0.245119, 0.314739, 0.115968, 0.629135 },
        new[] { 0.0446044, 0.0170118, 0.0134169, 0.014928, 0.0818952, 0.0279526, 2.74064e-06, 1.24306, 0.0235435, 0.433818, 0.0752952, 0.0156684, 0.00769209, 0.00598883, 0.0194969, 0.0237729, 0.0605068, 1.17986, 0.00984592, 0.039723 },
        new[] { 0.142671, 0.00172471, 0.391867, 0.796428, 0.0127552, 0.0507474, 0.0337799, 0.0169946, 0.143701, 0.0315845, 0.0130077, 0.0560163, 0.086296, 0.189149, 0.0377603, 0.0701466, 0.0617127, 0.0327986, 0.00600271, 0.0170779 },
        new[] { 0.00281745, 0.00552169, 0.00417499, 0.00218621, 0.00287303, 0.00978086, 0.00226513, 0.00229518, 0.000288688, 0.00312013, 0.00106406, 0.00244641, 0.00279557, 0.00165027, 0.00285057, 0.00125284, 0.00271746, 0.00320849, 0.00225774, 0.00348149 },
        new[] { 0.00322581, 0.00013552, 0.00597818, 0.00438741, 0.00193385, 0.0158901, 0.00243118, 0.00206323, 0.00656549, 0.00518845, 0.000562418, 0.00273016, 0.0121928, 0.00322314, 0.00579248, 0.00329082, 0.00288987, 0.00206985, 0.00227726, 0.00158929 },
        new[] { 0.14246, 0.0306225, 0.0639103, 0.0396449, 0.0154444, 0.0394262, 0.018336, 0.0452637, 0.0606921, 0.0412351, 0.0225931, 0.117688, 0.0752369, 0.0475692, 0.038186, 0.50948, 0.696177, 0.0708571, 0.0102097, 0.0178433 },
        new[] { 0.0177105, 0.00908289, 0.00274088, 0.00444563, 0.411122, 0.00282536, 1.4813e-06, 0.0384249, 1.47392e-06, 0.0931481, 0.0186396, 1.47581e-06, 0.00676848, 1.47629e-06, 1.47755e-06, 0.012354, 0.0111622, 0.035578, 0.0874503, 0.35553 },
        new[] { 0.668982, 0.0472318, 0.554692, 0.890999, 0.0440375, 0.336612, 0.107352, 0.16552, 0.822984, 0.267021, 0.0936297, 0.437926, 0.242805, 0.521498, 0.464298, 0.649512, 0.507446, 0.252405, 0.0151661, 0.0333911 },
        new[] { 0.304645, 0.0610182, 0.0139475, 0.0452959, 0.0312398, 1.47952e-06, 0.0113568, 0.3088088, 0.0448228, 0.209537, 0.0639208, 0.020799, 0.0641272, 0.0336194, 0.0248684, 0.0434541, 0.21585, 0.677503, 0.0052348, 0.00937749 },
    };
    private static readonly int[][] SiftRank =
    {
        new[] { 1, 6, 17, 10, 19, 3, 16, 12, 7, 14, 11, 15, 9, 8, 13, 2, 4, 5, 20, 18 },
        new[] { 2, 1, 19, 20, 10, 12, 16, 6, 17, 7, 8, 13, 14, 15, 18, 5, 4, 3, 9, 11 },
        new[] { 12, 17, 1, 2, 18, 9, 8, 15, 6, 19, 13, 3, 10, 5, 11, 4, 7, 16, 20, 14 },
        new[] { 10, 20, 3, 1, 18, 14, 6, 19, 4, 17, 12, 8, 11, 2, 5, 7, 9, 15, 16, 13 },
        new[] { 10, 12, 19, 18, 1, 16, 8, 6, 15, 4, 5, 14, 20, 17, 13, 11, 9, 7, 3, 2 },
        new[] { 2, 14, 5, 10, 17, 1, 9, 20, 6, 19, 15, 4, 11, 8, 12, 3, 7, 18, 13, 16 },
        new[] { 12, 18, 9, 5, 10, 14, 1, 20, 7, 17, 11, 3, 15, 4, 6, 8, 13, 19, 16, 2 },
        new[] { 8, 7, 16, 17, 5, 20, 19, 1, 12, 3, 4, 18, 13, 14, 15, 10, 6, 2, 11, 9 },
        new[] { 10, 19, 8, 4, 20, 13, 9, 17, 1, 16, 12, 5, 11, 3, 2, 6, 7, 15, 18, 14 },
        new[] { 9, 8, 19, 16, 5, 20, 15, 3, 14, 1, 2, 18, 17, 11, 12, 13, 7, 4, 10, 6 },
        new[] { 8, 12, 20, 16, 5, 19, 15, 3, 10, 2, 1, 17, 18, 6, 11, 14, 7, 4, 13, 9 },
        new[] { 11, 15, 2, 8, 17, 9, 4, 18, 7, 19, 14, 1, 12, 5, 10, 3, 6, 16, 20, 13 },
        new[] { 3, 16, 8, 6, 19, 11, 12, 15, 4, 17, 14, 9, 1, 7, 10, 2, 5, 13, 20, 18 },
        new[] { 11, 19, 8, 2, 20, 14, 5, 18, 3, 16, 9, 6, 12, 1, 4, 7, 10, 17, 15, 13 },
        new[] { 10, 20, 11, 4, 18, 15, 5, 19, 2, 14, 9, 6, 13, 3, 1, 7, 8, 16, 17, 12 },
        new[] { 3, 12, 8, 6, 18, 9, 13, 17, 7, 19, 14, 4, 11, 5, 10, 1, 2, 15, 20, 16 },
        new[] { 3, 11, 12, 10, 19, 16, 18, 9, 7, 15, 6, 4, 13, 8, 14, 2, 1, 5, 20, 17 },
        new[] { 6, 7, 20, 14, 8, 19, 18, 2, 12, 3, 4, 17, 13, 11, 15, 10, 5, 1, 16, 9 },
        new[] { 11, 7, 20, 16, 3, 10, 8, 12, 17, 5, 4, 19, 18, 6, 13, 14, 9, 15, 1, 2 },
        new[] { 13, 17, 20, 15, 2, 19, 4, 8, 14, 6, 5, 16, 18, 9, 12, 11, 10, 7, 3, 1 },
    };


    /// <summary>SIFT call for one substitution.</summary>
    public enum SiftPrediction
    {
        /// <summary>Score &gt;= 0.05.</summary>
        Tolerated,
        /// <summary>Score &lt; 0.05.</summary>
        Deleterious
    }

    /// <summary>SIFT result for one substitution (the columns of a sift4g <c>.SIFTprediction</c> line).</summary>
    /// <param name="Substitution">As given, e.g. <c>K2S</c>.</param>
    /// <param name="Position">1-based position in the query.</param>
    /// <param name="Score">Normalised probability of the alternate residue (1 = the most frequent residue).</param>
    /// <param name="Prediction">Deleterious below <see cref="SiftDeleteriousThreshold"/>.</param>
    /// <param name="MedianSequenceInformation">Median over all positions of (log2 20 - entropy) of the sequences that cover this position (sift4g column 4); small = diverse alignment.</param>
    /// <param name="SequencesAtPosition">Sequences (query included) with a residue at the position (column 5).</param>
    /// <param name="TotalSequences">Sequences in the alignment, query included (column 6).</param>
    /// <param name="ReferenceResidueWarning">sift4g's warning "not allowed": the query's own residue scores below the threshold although the alignment is diverse (median below 3.25).</param>
    public readonly record struct SiftResult(
        string Substitution,
        int Position,
        double Score,
        SiftPrediction Prediction,
        double MedianSequenceInformation,
        int SequencesAtPosition,
        int TotalSequences,
        bool ReferenceResidueWarning);

    /// <summary>
    /// SIFT scores of every residue at every position of a query, computed from an alignment of homologs
    /// (<see cref="BuildSiftProfile"/>).
    /// </summary>
    public sealed class SiftProfile
    {
        private readonly double[][] _scores;
        private readonly int[] _sequencesAtPosition;
        private readonly string[] _alignment; // query first
        private readonly double?[] _median;

        internal SiftProfile(string query, string[] alignment, double[][] scores, int[] sequencesAtPosition)
        {
            Query = query;
            _alignment = alignment;
            _scores = scores;
            _sequencesAtPosition = sequencesAtPosition;
            _median = new double?[query.Length];
        }

        /// <summary>The query protein (upper case).</summary>
        public string Query { get; }

        /// <summary>Sequences of the alignment, query included, after selection, the 399 limit and the identity filter.</summary>
        public int TotalSequences => _alignment.Length;

        /// <summary>SIFT score of <paramref name="residue"/> at the 1-based <paramref name="position"/>.</summary>
        public double Score(int position, char residue)
        {
            CheckPosition(position);
            int a = SiftResidues.IndexOf(char.ToUpperInvariant(residue));
            if (a < 0)
                throw new ArgumentException($"'{residue}' is not one of the 20 standard amino acids.", nameof(residue));
            return _scores[position - 1][a];
        }

        /// <summary>Sequences (query included) with a standard residue at the 1-based <paramref name="position"/>.</summary>
        public int SequencesAt(int position)
        {
            CheckPosition(position);
            return _sequencesAtPosition[position - 1];
        }

        /// <summary>
        /// sift4g's median sequence information for the 1-based <paramref name="position"/>: the sequences with a residue
        /// there are re-weighted and the median over all positions of log2(20) + sum p log2 p is taken.
        /// </summary>
        public double MedianSequenceInformation(int position)
        {
            CheckPosition(position);
            return _median[position - 1] ??= ComputeMedianSequenceInformation(position - 1);
        }

        private void CheckPosition(int position)
        {
            if (position < 1 || position > Query.Length)
                throw new ArgumentOutOfRangeException(nameof(position), position, $"Position must be in [1, {Query.Length}].");
        }

        // addMedianSeqInfo / calculateMedianSeqInfo of sift_scores.cpp. The median is the usual one (mean of the two
        // central values); sift4g's getMedian sorts only the first n-1 values (std::sort(&a[0], &a[len-1])).
        private double ComputeMedianSequenceInformation(int pos)
        {
            var subset = _alignment.Where(s => SiftValid(s[pos])).ToList();
            if (subset.Count == 0)
                return 0.0;

            int length = Query.Length;
            var raw = new double[length][];
            for (int p = 0; p < length; p++) raw[p] = new double[20];
            CountResidues(subset, unit: true, raw, out _);
            double[] weights = SiftSequenceWeights(subset, raw, out _);

            var percent = BackgroundWeightedPercent(subset, weights, length);
            var info = new double[length];
            for (int p = 0; p < length; p++)
            {
                double total = 0;
                for (int a = 0; a < 20; a++) total += percent[p][a];
                double r = 0;
                for (int a = 0; a < 20; a++)
                {
                    double t = percent[p][a] / total; // NaN when total = 0, skipped like sift4g
                    if (t > 0) r += t * Math.Log(t);
                }
                info[p] = r / Math.Log(2.0) + Log2Of20;
            }
            return StatisticsHelper.Median(info);
        }
    }

    // valid_amino_acid of sift_prediction: everything except B Z J O U X - *.
    private static bool SiftValid(char c) => ResidueIndex(c) >= 0;

    private static int ResidueIndex(char c) => SiftResidues.IndexOf(c);

    /// <summary>
    /// SIFT / SIFT 4G profile of a query from an alignment of homologs (Ng &amp; Henikoff 2003; Vaser et al. 2016).
    /// </summary>
    /// <param name="query">Query protein, the 20 standard residues.</param>
    /// <param name="homologs">
    /// Homologs aligned to the query, closest first, each exactly as long as the query: residue <c>i</c> is the homolog
    /// residue aligned to query residue <c>i</c>, <c>-</c> or <c>X</c> where there is none (insertions relative to the
    /// query removed). Letters are case-folded; <c>B</c> and <c>Z</c> count only in the median sequence information.
    /// </param>
    /// <param name="maxSequenceIdentity">
    /// Homologs at least this identical (percent, over the columns where both have a standard residue) to the query are
    /// dropped (sift4g <c>--seq-identity</c>, default 100: identical copies of the query are removed).
    /// </param>
    /// <param name="medianThreshold">
    /// When set, homologs are added in the given order only until the median conservation of the alignment is at most
    /// this value (sift4g <c>--median-threshold</c>, default there 2.75; SIFT's default 3.0). Null (default) uses all
    /// homologs, as for an alignment the caller already selected.
    /// </param>
    /// <returns>Scores of all 20 residues at every position.</returns>
    /// <exception cref="ArgumentException">Invalid query, or a homolog whose length differs from the query's.</exception>
    public static SiftProfile BuildSiftProfile(
        string query,
        IEnumerable<string> homologs,
        double maxSequenceIdentity = 100.0,
        double? medianThreshold = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(query);
        ArgumentNullException.ThrowIfNull(homologs);
        if (double.IsNaN(maxSequenceIdentity) || maxSequenceIdentity <= 0)
            throw new ArgumentOutOfRangeException(nameof(maxSequenceIdentity), "Must be positive.");

        string q = query.ToUpperInvariant();
        foreach (char c in q)
            if (!SiftValid(c))
                throw new ArgumentException($"Query residue '{c}' is not one of the 20 standard amino acids.", nameof(query));

        var hits = new List<string>();
        foreach (string h in homologs)
        {
            ArgumentNullException.ThrowIfNull(h);
            if (h.Length != q.Length)
                throw new ArgumentException(
                    $"Homolog {hits.Count + 1} has length {h.Length}; it must be aligned to the query (length {q.Length}).", nameof(homologs));
            hits.Add(h.ToUpperInvariant());
        }

        if (medianThreshold is { } threshold)
        {
            int keep = SelectByMedian(hits, q.Length, threshold);
            hits.RemoveRange(keep, hits.Count - keep);
        }
        if (hits.Count > SiftMaxHomologs)
            hits.RemoveRange(SiftMaxHomologs, hits.Count - SiftMaxHomologs);
        hits.RemoveAll(h => PercentIdentity(q, h) >= maxSequenceIdentity);

        var alignment = new List<string>(hits.Count + 1) { q };
        alignment.AddRange(hits);
        int length = q.Length;

        var raw = new double[length][];
        for (int p = 0; p < length; p++) raw[p] = new double[20];
        CountResidues(alignment, unit: true, raw, out var stored);
        double[] weights = SiftSequenceWeights(alignment, raw, out var different);

        var weighted = new double[length][];
        for (int p = 0; p < length; p++) weighted[p] = new double[20];
        var weightedTotal = new double[length];
        for (int s = 0; s < alignment.Count; s++)
            for (int p = 0; p < length; p++)
            {
                int a = ResidueIndex(alignment[s][p]);
                if (a < 0) continue;
                weighted[p][a] += weights[s];
                weightedTotal[p] += weights[s];
            }

        var scores = new double[length][];
        for (int p = 0; p < length; p++)
        {
            int top = ArgMax(weighted[p]);
            double epsilon = 0;
            if (different[p] != 1)
            {
                double sum = 0, tot = 0;
                for (int a = 0; a < 20; a++)
                {
                    sum += SiftRank[top][a] * weighted[p][a];
                    tot += weighted[p][a];
                }
                epsilon = Math.Exp(sum / tot);
            }

            double[] pseudo = DirichletPseudocounts(weighted[p]);
            var row = new double[20];
            for (int a = 0; a < 20; a++)
                row[a] = (weighted[p][a] + epsilon * pseudo[a]) / (weightedTotal[p] + epsilon);
            double max = row[ArgMax(row)];
            for (int a = 0; a < 20; a++) row[a] /= max;
            scores[p] = row;
        }

        var storedInt = stored.Select(x => (int)x).ToArray();
        return new SiftProfile(q, alignment.ToArray(), scores, storedInt);
    }

    /// <summary>
    /// SIFT prediction for substitutions such as <c>K2S</c> (reference residue, 1-based position, alternate residue):
    /// the lines of a sift4g <c>.SIFTprediction</c> file.
    /// </summary>
    /// <exception cref="FormatException">A substitution is not <c>^[A-Z][0-9]+[A-Z]</c>.</exception>
    /// <exception cref="ArgumentException">The reference residue differs from the query's (sift4g skips the protein), or a residue is not standard.</exception>
    public static IReadOnlyList<SiftResult> PredictSift(SiftProfile profile, IEnumerable<string> substitutions)
    {
        ArgumentNullException.ThrowIfNull(profile);
        ArgumentNullException.ThrowIfNull(substitutions);
        var results = new List<SiftResult>();
        foreach (string text in substitutions)
        {
            var m = SubstitutionPattern.Match(text ?? "");
            if (!m.Success)
                throw new FormatException($"'{text}' is not a substitution such as K2S.");
            char reference = m.Groups[1].Value[0];
            int position = int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture);
            char alternate = m.Groups[3].Value[0];
            if (position < 1 || position > profile.Query.Length)
                throw new ArgumentOutOfRangeException(nameof(substitutions), $"Position of '{text}' is outside the query (length {profile.Query.Length}).");
            if (profile.Query[position - 1] != reference)
                throw new ArgumentException($"'{text}' assumes {reference} at position {position}, the query has {profile.Query[position - 1]}.", nameof(substitutions));

            double score = profile.Score(position, alternate);
            double median = profile.MedianSequenceInformation(position);
            bool warning = profile.Score(position, reference) < SiftDeleteriousThreshold && median < SiftAdequateSequenceInformation;
            results.Add(new SiftResult(
                m.Value, position, score,
                score >= SiftDeleteriousThreshold ? SiftPrediction.Tolerated : SiftPrediction.Deleterious,
                median, profile.SequencesAt(position), profile.TotalSequences, warning));
        }
        return results;
    }

    private static readonly Regex SubstitutionPattern = new(@"^([A-Z])([0-9]+)([A-Z])", RegexOptions.Compiled | RegexOptions.CultureInvariant);

    /// <summary>
    /// Returns <paramref name="annotation"/> with <see cref="VariantAnnotation.SiftScore"/> set when it is a single
    /// missense substitution (<c>p.K6E</c>, one-letter code) whose reference residue is the profile's residue at
    /// <see cref="VariantAnnotation.ProteinPosition"/>; otherwise returned unchanged.
    /// </summary>
    public static VariantAnnotation WithSiftScore(VariantAnnotation annotation, SiftProfile profile)
    {
        ArgumentNullException.ThrowIfNull(profile);
        if (annotation.AminoAcidChange is not { } change || annotation.ProteinPosition is not { } position)
            return annotation;
        var m = HgvsMissensePattern.Match(change);
        if (!m.Success || m.Groups[1].Value == m.Groups[3].Value)
            return annotation;
        if (int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture) != position
            || position < 1 || position > profile.Query.Length
            || profile.Query[position - 1] != m.Groups[1].Value[0]
            || ResidueIndex(m.Groups[3].Value[0]) < 0)
            return annotation;
        return annotation with { SiftScore = profile.Score(position, m.Groups[3].Value[0]) };
    }

    private static readonly Regex HgvsMissensePattern = new(@"^p\.([A-Z])([0-9]+)([A-Z])$", RegexOptions.Compiled | RegexOptions.CultureInvariant);

    private static int ArgMax(double[] v)
    {
        int best = 0;
        for (int i = 1; i < v.Length; i++)
            if (v[i] > v[best]) best = i;
        return best;
    }

    // createMatrix with unit weights: raw counts of standard residues per position and the number stored.
    private static void CountResidues(IReadOnlyList<string> alignment, bool unit, double[][] counts, out double[] stored)
    {
        int length = counts.Length;
        stored = new double[length];
        foreach (string s in alignment)
            for (int p = 0; p < length; p++)
            {
                int a = ResidueIndex(s[p]);
                if (a < 0) continue;
                counts[p][a] += 1;
                stored[p] += 1;
            }
    }

    // calcSeqWeights: position-based weights (Henikoff &amp; Henikoff 1994): sum over positions of 1 / (distinct residues
    // x count of the sequence's residue), normalised to sum to the number of sequences.
    private static double[] SiftSequenceWeights(IReadOnlyList<string> alignment, double[][] counts, out double[] distinct)
    {
        int length = counts.Length;
        distinct = new double[length];
        for (int p = 0; p < length; p++)
            for (int a = 0; a < 20; a++)
                if (counts[p][a] > 0) distinct[p] += 1;

        var weights = new double[alignment.Count];
        double total = 0;
        for (int s = 0; s < alignment.Count; s++)
        {
            for (int p = 0; p < length; p++)
            {
                int a = ResidueIndex(alignment[s][p]);
                if (a >= 0 && counts[p][a] > 0)
                    weights[s] += 1.0 / (distinct[p] * counts[p][a]);
            }
            total += weights[s];
        }
        for (int s = 0; s < weights.Length; s++)
            weights[s] = weights[s] / total * alignment.Count;
        return weights;
    }

    // add_diric_values: posterior-mean pseudocounts of the 13-component Dirichlet mixture, normalised over the 20 residues.
    private static double[] DirichletPseudocounts(double[] counts)
    {
        int k = SiftMixtureWeights.Length;
        double n = counts.Sum();
        var logProbN = new double[k];
        for (int j = 0; j < k; j++)
        {
            logProbN[j] = StatisticsHelper.LogGamma(n + 1.0) + StatisticsHelper.LogGamma(SiftMixtureAlphaTotals[j])
                          - StatisticsHelper.LogGamma(n + SiftMixtureAlphaTotals[j]);
            for (int a = 0; a < 20; a++)
                logProbN[j] += StatisticsHelper.LogGamma(counts[a] + SiftMixtureAlpha[j][a])
                               - StatisticsHelper.LogGamma(counts[a] + 1.0)
                               - StatisticsHelper.LogGamma(SiftMixtureAlpha[j][a]);
        }

        double denominator = Math.Log(SiftMixtureWeights[0]) + logProbN[0];
        for (int j = 1; j < k; j++)
        {
            double t = Math.Log(SiftMixtureWeights[j]) + logProbN[j];
            denominator = denominator > t
                ? denominator + Math.Log(1.0 + Math.Exp(t - denominator))
                : t + Math.Log(1.0 + Math.Exp(denominator - t));
        }

        var result = new double[20];
        double sum = 0;
        for (int a = 0; a < 20; a++)
        {
            for (int j = 0; j < k; j++)
                result[a] += Math.Exp(Math.Log(SiftMixtureWeights[j]) + logProbN[j] - denominator) * SiftMixtureAlpha[j][a];
            sum += result[a];
        }
        for (int a = 0; a < 20; a++) result[a] /= sum;
        return result;
    }

    // basic_matrix_construction: weights / background frequency per residue (B and Z shared between D,N and E,Q by
    // their background frequencies), then 100 x share of the column total.
    private static double[][] BackgroundWeightedPercent(IReadOnlyList<string> alignment, double[] weights, int length)
    {
        int D = ResidueIndex('D'), N = ResidueIndex('N'), E = ResidueIndex('E'), Q = ResidueIndex('Q');
        double fD = SiftBackgroundFrequencies[D], fN = SiftBackgroundFrequencies[N];
        double fE = SiftBackgroundFrequencies[E], fQ = SiftBackgroundFrequencies[Q];
        double partD = fD / (fD + fN), partN = fN / (fD + fN), partE = fE / (fE + fQ), partQ = fQ / (fE + fQ);

        var matrix = new double[length][];
        for (int p = 0; p < length; p++)
        {
            matrix[p] = new double[20];
            double total = 0;
            for (int s = 0; s < alignment.Count; s++)
            {
                char c = alignment[s][p];
                if (c == 'B')
                {
                    double d = partD * weights[s] / fD, n = partN * weights[s] / fN;
                    matrix[p][D] += d; matrix[p][N] += n; total += d + n;
                }
                else if (c == 'Z')
                {
                    double e = partE * weights[s] / fE, q = partQ * weights[s] / fQ;
                    matrix[p][E] += e; matrix[p][Q] += q; total += e + q;
                }
                else if (ResidueIndex(c) is var a and >= 0)
                {
                    double v = weights[s] / SiftBackgroundFrequencies[a];
                    matrix[p][a] += v; total += v;
                }
            }
            for (int a = 0; a < 20; a++)
                matrix[p][a] = matrix[p][a] * 100.0 / total;
        }
        return matrix;
    }

    // percent identity of sift_scores.cpp remove_seqs_percent_identical_to_query (columns where both are standard).
    private static double PercentIdentity(string query, string other)
    {
        double identical = 0, total = 0;
        for (int i = 0; i < query.Length; i++)
        {
            if (SiftValid(query[i]) && SiftValid(other[i]))
            {
                total++;
                if (query[i] == other[i]) identical++;
            }
        }
        return identical / total * 100.0; // NaN when nothing is comparable: never removed
    }

    // alignmentsSelect of select_alignments.cpp: number of leading homologs kept, adding one at a time until the median
    // over positions of (log2 20 + sum p log2 p) is at most the threshold; every non-X residue counts.
    private static int SelectByMedian(List<string> hits, int length, double threshold)
    {
        var counts = new int[length][];
        for (int p = 0; p < length; p++) counts[p] = new int[26];
        var valid = new int[length];
        var info = new double[length];
        double median = Log2Of20;
        int i;
        for (i = 1; median > threshold && i <= hits.Count; i++)
        {
            string s = hits[i - 1];
            for (int p = 0; p < length; p++)
            {
                int idx = s[p] - 'A';
                if (s[p] != 'X' && idx >= 0 && idx < 26)
                {
                    counts[p][idx]++;
                    valid[p]++;
                }
                double sum = 0;
                foreach (int n in counts[p])
                    if (n != 0)
                    {
                        double f = n / (double)valid[p];
                        sum += f * Math.Log2(f);
                    }
                info[p] = sum + Log2Of20;
            }
            median = StatisticsHelper.Median(info);
        }
        return i - 1;
    }
}
