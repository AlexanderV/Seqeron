using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// metapredict convenience API that returns more than one network's output or works on records (idptools/metapredict 3.1.1, MIT,
// metapredict/meta.py): predict_all, percent_disorder, predict_disorder_fasta, predict_pLDDT_fasta. They add no model: each calls the
// per-sequence functions of DisorderPredictor.Metapredict.cs / .Metapredict.Domains.cs exactly as meta.py calls backend/predictor.py
// (default normalisation and 4-decimal float32 rounding), and the FASTA functions pass the records through protfasta's
// read_fasta(invalid_sequence_action = ...) rules (protfasta 0.1.28 io.py / _configs.py). Plotting (graph_disorder, graph_pLDDT) is a
// matplotlib figure of these numbers and not an algorithm.
public static partial class DisorderPredictor
{
    /// <summary>The five networks <c>predict_all</c> runs: the disorder networks V1-V3 and the pLDDT regressors V1-V2.</summary>
    public sealed record MetapredictNetworkSet(MetapredictNetwork DisorderV1, MetapredictNetwork DisorderV2, MetapredictNetwork DisorderV3,
        MetapredictNetwork PlddtV1, MetapredictNetwork PlddtV2)
    {
        /// <summary>Loads the five networks from a metapredict installation / checkout root, or from a flat directory holding the five files (<see cref="MetapredictNetwork.DefaultFileName(MetapredictVersion)"/>).</summary>
        /// <exception cref="FileNotFoundException">A network file is missing.</exception>
        /// <exception cref="FormatException">A file is not a readable network of its generation.</exception>
        public static MetapredictNetworkSet LoadFromPath(string path) => new(
            MetapredictNetwork.LoadFromPath(path, MetapredictVersion.V1), MetapredictNetwork.LoadFromPath(path, MetapredictVersion.V2),
            MetapredictNetwork.LoadFromPath(path, MetapredictVersion.V3),
            MetapredictNetwork.LoadFromPath(path, PlddtVersion.V1), MetapredictNetwork.LoadFromPath(path, PlddtVersion.V2));
    }

    /// <summary>The five outputs of <c>metapredict.predict_all</c>, in the reference tuple order (pLDDT as 0-1 fractions).</summary>
    public sealed record MetapredictAllResult(double[] PlddtV1, double[] PlddtV2, double[] DisorderV1, double[] DisorderV2, double[] DisorderV3);

    /// <summary>How <see cref="PercentDisorder"/> counts disorder (<c>mode</c> of <c>metapredict.percent_disorder</c>).</summary>
    public enum PercentDisorderMode
    {
        /// <summary>The fraction of residues whose score is at least the threshold.</summary>
        Threshold,
        /// <summary>The fraction of residues inside the IDRs of <see cref="PredictMetapredictDomains"/>.</summary>
        DisorderDomains,
    }

    /// <summary><c>invalid_sequence_action</c> of protfasta's <c>read_fasta</c> (used by the metapredict FASTA functions).</summary>
    public enum InvalidSequenceAction
    {
        /// <summary>Keep the record as read (upper-cased); the network then rejects a non-standard residue.</summary>
        Ignore,
        /// <summary>Reject a record with a residue outside the 20 standard amino acids.</summary>
        Fail,
        /// <summary>Drop every record with a residue outside the 20 standard amino acids.</summary>
        Remove,
        /// <summary>metapredict's default: convert B to N, U to C, X to G, Z to Q, delete '*', '-' and blanks; reject what is still invalid.</summary>
        Convert,
        /// <summary>Convert, then keep whatever is left (the network rejects a remaining non-standard residue).</summary>
        ConvertIgnore,
        /// <summary>Convert, then drop the records that are still invalid.</summary>
        ConvertRemove,
    }

    /// <summary>One FASTA record with its (converted) sequence and per-residue scores (the value of the reference dictionary <c>{header: [sequence, scores]}</c>).</summary>
    public sealed record MetapredictFastaRecord(string Header, string Sequence, double[] Scores);

    /// <summary>
    /// <c>metapredict.predict_all</c>: pLDDT V1 and V2 (0-1), disorder V1, V2 and V3 of one sequence, each as the reference computes it
    /// (clipped to [0, 1], rounded to 4 decimals in single precision unless <paramref name="roundValues"/> is false).
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive).</param>
    /// <param name="networks">The five networks (<see cref="MetapredictNetworkSet.LoadFromPath"/>).</param>
    /// <param name="roundValues">Round to 4 decimals as <c>predict_all</c> does (default); false returns full precision.</param>
    /// <exception cref="ArgumentException">The sequence is null/empty or has a non-standard residue, or a network is of the wrong kind.</exception>
    public static MetapredictAllResult PredictMetapredictAll(string sequence, MetapredictNetworkSet networks, bool roundValues = true)
    {
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        ArgumentNullException.ThrowIfNull(networks);
        return new MetapredictAllResult(
            PredictPlddt(sequence, networks.PlddtV1, returnDecimals: true, roundValues: roundValues),
            PredictPlddt(sequence, networks.PlddtV2, returnDecimals: true, roundValues: roundValues),
            RoundedDisorder(sequence, networks.DisorderV1, true, roundValues),
            RoundedDisorder(sequence, networks.DisorderV2, true, roundValues),
            RoundedDisorder(sequence, networks.DisorderV3, true, roundValues));
    }

    private static double[] RoundedDisorder(string sequence, MetapredictNetwork network, bool normalized, bool roundValues)
    {
        var scores = PredictMetapredict(sequence, network, normalized);
        if (roundValues)
            for (int i = 0; i < scores.Length; i++) scores[i] = RoundToFourDecimalsSingle(scores[i]);
        return scores;
    }

    /// <summary>
    /// <c>metapredict.percent_disorder</c>: the percentage (0-100, rounded to 3 decimals) of residues that are disordered, by the
    /// per-residue threshold (<c>score &gt;= threshold</c> on the 4-decimal rounded scores) or by the IDRs of the domain decomposition.
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive).</param>
    /// <param name="network">The caller's disorder network.</param>
    /// <param name="disorderThreshold">Null: the network's <see cref="MetapredictNetwork.DefaultThreshold"/> (0.42 V1, 0.5 V2/V3); otherwise in [0, 1].</param>
    /// <param name="mode">Per-residue threshold (default) or domain decomposition.</param>
    /// <exception cref="ArgumentException">The sequence is null/empty or has a non-standard residue, or the network is a pLDDT network.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The threshold is not finite or outside [0, 1], or the mode is undefined.</exception>
    public static double PercentDisorder(string sequence, MetapredictNetwork network, double? disorderThreshold = null, PercentDisorderMode mode = PercentDisorderMode.Threshold)
    {
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        ArgumentNullException.ThrowIfNull(network);
        if (network.PlddtGeneration != null) throw new ArgumentException("A pLDDT network predicts pLDDT, not disorder: use PredictPlddt.", nameof(network));
        if (!Enum.IsDefined(mode)) throw new ArgumentOutOfRangeException(nameof(mode), mode, "Mode must be Threshold or DisorderDomains.");
        double threshold = disorderThreshold ?? network.DefaultThreshold;
        ArgumentGuard.ThrowIfNotFinite(threshold);
        if (threshold is < 0.0 or > 1.0)
            throw new ArgumentOutOfRangeException(nameof(disorderThreshold), threshold, "The disorder threshold must lie in [0, 1].");

        double fraction;
        if (mode == PercentDisorderMode.Threshold)
        {
            var scores = RoundedDisorder(sequence, network, true, true);
            fraction = scores.Count(s => s >= threshold) / (double)scores.Length;
        }
        else
        {
            var idrs = PredictMetapredictDomains(sequence, network, threshold).Disordered;
            fraction = idrs.Sum(d => d.End - d.Start) / (double)sequence.Length;
        }
        // Python round(100 * fraction, 3): the exact value of the double, ties to even
        return double.Parse(PerlNumberFormat.Fixed(100 * fraction, 3), CultureInfo.InvariantCulture);
    }

    private const string StandardResidues = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>
    /// The record preparation of protfasta's <c>read_fasta(filepath, invalid_sequence_action = action)</c> (header kept whole, sequence
    /// upper-cased): a duplicate header, a header without sequence and (for <see cref="InvalidSequenceAction.Fail"/>, <see cref="InvalidSequenceAction.Convert"/>)
    /// a residue that is still invalid are errors; <see cref="InvalidSequenceAction.Remove"/> / <see cref="InvalidSequenceAction.ConvertRemove"/> drop such records.
    /// </summary>
    /// <exception cref="FormatException">protfasta would raise a <c>ProtfastaException</c> for the records.</exception>
    public static IReadOnlyList<(string Header, string Sequence)> PrepareFastaRecords(IEnumerable<(string Header, string Sequence)> records, InvalidSequenceAction action = InvalidSequenceAction.Convert)
    {
        ArgumentNullException.ThrowIfNull(records);
        if (!Enum.IsDefined(action)) throw new ArgumentOutOfRangeException(nameof(action), action, "Unknown invalid-sequence action.");
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var result = new List<(string, string)>();
        bool convert = action is InvalidSequenceAction.Convert or InvalidSequenceAction.ConvertIgnore or InvalidSequenceAction.ConvertRemove;
        foreach (var (header, raw) in records)
        {
            if (string.IsNullOrEmpty(raw)) throw new FormatException($"Found a header with no sequence after it ({header}).");
            if (!seen.Add(header)) throw new FormatException($"Found duplicate header ({header}).");
            string seq = SequenceCase.ToUpperAscii(raw);
            if (convert)
            {
                seq = ConvertProtfasta(seq);
                if (seq.Length == 0) throw new FormatException($"Converting invalid residues left no sequence at all for header ({header}).");
            }
            bool valid = seq.All(c => StandardResidues.Contains(c));
            if (!valid)
            {
                if (action is InvalidSequenceAction.Fail or InvalidSequenceAction.Convert)
                    throw new FormatException($"Failed on invalid amino acid in the sequence of header ({header}): '{seq.First(c => !StandardResidues.Contains(c))}'.");
                if (action is InvalidSequenceAction.Remove or InvalidSequenceAction.ConvertRemove) continue;
            }
            result.Add((header, seq));
        }
        return result;
    }

    // protfasta STANDARD_CONVERSION: B->N, U->C, X->G, Z->Q, '*', '-' and ' ' deleted (single pass).
    private static string ConvertProtfasta(string sequence)
    {
        var sb = new System.Text.StringBuilder(sequence.Length);
        foreach (char c in sequence)
        {
            switch (c)
            {
                case 'B': sb.Append('N'); break;
                case 'U': sb.Append('C'); break;
                case 'X': sb.Append('G'); break;
                case 'Z': sb.Append('Q'); break;
                case '*' or '-' or ' ': break;
                default: sb.Append(c); break;
            }
        }
        return sb.ToString();
    }

    /// <summary><c>metapredict.predict_disorder_fasta</c>: the disorder score of every record (<see cref="PrepareFastaRecords"/>, then <see cref="PredictMetapredict"/> rounded to 4 decimals as the reference).</summary>
    /// <param name="records">Header (the whole line after '&gt;') and sequence of each record, in file order.</param>
    /// <param name="network">The caller's disorder network.</param>
    /// <param name="normalized">Clip to [0, 1] (metapredict default).</param>
    /// <param name="invalidSequenceAction">protfasta's handling of non-standard residues (default: convert).</param>
    /// <param name="roundValues">Round to 4 decimals as the reference (default).</param>
    public static IReadOnlyList<MetapredictFastaRecord> PredictMetapredictFasta(IEnumerable<(string Header, string Sequence)> records, MetapredictNetwork network,
        bool normalized = true, InvalidSequenceAction invalidSequenceAction = InvalidSequenceAction.Convert, bool roundValues = true)
    {
        ArgumentNullException.ThrowIfNull(network);
        return PrepareFastaRecords(records, invalidSequenceAction)
            .Select(r => new MetapredictFastaRecord(r.Header, r.Sequence, RoundedDisorder(r.Sequence, network, normalized, roundValues))).ToList();
    }

    /// <summary><c>metapredict.predict_pLDDT_fasta</c>: the predicted pLDDT (0-100, <see cref="PredictPlddt"/> with the reference defaults) of every record.</summary>
    /// <param name="records">Header and sequence of each record, in file order.</param>
    /// <param name="network">The caller's pLDDT network.</param>
    /// <param name="invalidSequenceAction">protfasta's handling of non-standard residues (default: convert).</param>
    /// <param name="roundValues">Round to 4 decimals in single precision as the reference (default).</param>
    public static IReadOnlyList<MetapredictFastaRecord> PredictPlddtFasta(IEnumerable<(string Header, string Sequence)> records, MetapredictNetwork network,
        InvalidSequenceAction invalidSequenceAction = InvalidSequenceAction.Convert, bool roundValues = true)
    {
        ArgumentNullException.ThrowIfNull(network);
        return PrepareFastaRecords(records, invalidSequenceAction)
            .Select(r => new MetapredictFastaRecord(r.Header, r.Sequence, PredictPlddt(r.Sequence, network, roundValues: roundValues))).ToList();
    }
}
