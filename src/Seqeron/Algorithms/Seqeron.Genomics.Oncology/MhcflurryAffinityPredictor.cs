using Seqeron.Genomics.Infrastructure;
using System.Buffers.Binary;
using System.Collections.ObjectModel;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// A faithful C# port of MHCflurry's Class I pan-allele binding-<b>affinity</b> (BA) neural-network
/// predictor (the <c>Class1AffinityPredictor</c> / <c>Class1NeuralNetwork</c> forward pass).
/// <para>
/// Given a peptide and an HLA allele, the predictor reproduces MHCflurry's pipeline:
/// </para>
/// <list type="number">
/// <item><description>encode the peptide with the BLOSUM62 <c>left_pad_centered_right_pad</c> scheme
/// (3 copies — left-aligned, centred, right-aligned — at <c>max_length</c>=15, giving 45×21 = 945 values);</description></item>
/// <item><description>encode the allele's 37-residue MHC-pocket <i>pseudosequence</i> with BLOSUM62 (37×21 = 777 values);</description></item>
/// <item><description>concatenate (peptide-flat then allele-flat) and run the feed-forward dense network
/// (<c>tanh</c> hidden layers, optional MHCflurry "with-skip-connections" densenet wiring, <c>sigmoid</c> output);</description></item>
/// <item><description>map the [0,1] output to IC50 (nM) via <c>IC50 = 50000^(1 − output)</c> (<c>regression_target.to_ic50</c>);</description></item>
/// <item><description>aggregate an ensemble of networks by the geometric mean of the per-network IC50s
/// (the default <c>centrality_measure="mean"</c> applied in log space: <c>exp(mean(log(ic50)))</c>);</description></item>
/// <item><description>optionally map the ensemble IC50 to MHCflurry's per-allele <b>percent rank</b>
/// (<c>prediction_percentile</c>: the percentile of the IC50 among the IC50s that the allele predicts for random
/// peptides; lower = stronger binder) with the caller-supplied <c>percent_ranks.csv</c> of the model release
/// (<see cref="LoadPercentRankTable(Stream)"/>, <see cref="PredictPercentRank"/>, <see cref="PredictIc50AndPercentRank"/>).</description></item>
/// </list>
/// <para>
/// <b>Input contract.</b> The prediction entry points accept what <c>Class1AffinityPredictor.predict(throw=True)</c>
/// accepts: a peptide of 5–15 standard amino acids (<see cref="IsSupportedPeptide"/>) and an allele under its
/// canonical MHCflurry name (exact-key table lookup; <c>normalize_allele_name</c> is the job of the MHC-WEIGHTS-001
/// model-directory entry point). <see cref="EncodePeptide"/> / <see cref="EncodePseudosequence"/> on their own are
/// the lenient encoders (<c>allow_unsupported_amino_acids=True</c>: unknown letters become the X vector).
/// The class holds no mutable state (the pseudosequence table is a thread-safe <see cref="Lazy{T}"/>), so every
/// member may be called concurrently. Research-grade, not for clinical or diagnostic use.
/// </para>
/// <para>
/// <b>Source.</b> MHCflurry (Apache License 2.0), github.com/openvax/mhcflurry — modules
/// <c>amino_acid.py</c> (BLOSUM62, amino-acid order <c>ACDEFGHIKLMNPQRSTVWYX</c>),
/// <c>encodable_sequences.py</c> (<c>left_pad_centered_right_pad</c>), <c>class1_neural_network.py</c>
/// (<c>make_network</c>, <c>predict</c>), <c>regression_target.py</c> (<c>to_ic50</c>),
/// <c>ensemble_centrality.py</c> (<c>mean</c>), <c>percent_rank_transform.py</c> /
/// <c>histogram_percent_rank_transform.py</c> (the percent-rank transform, implemented once in
/// <see cref="PercentRankTable"/>), and the <c>models_class1_pan</c> (release 20200610) network
/// architecture/weights. O'Donnell, Rubinsteyn, Laserson, "MHCflurry 2.0", Cell Systems 11(1):42-48.e7 (2020),
/// doi:10.1016/j.cels.2020.06.010. The bundled pseudosequence table and the Apache NOTICE are under
/// <c>Resources/</c>.
/// </para>
/// <para>
/// <b>Bundling.</b> The 37-residue allele pseudosequence table is bundled as an embedded resource. The trained
/// weight ensemble is large (~80 MB across the 10-network <c>models_class1_pan</c> ensemble), so the weights are
/// <b>not</b> embedded; they are loaded from a caller-supplied MHCflurry weight pack stream (see
/// <see cref="LoadWeightPack(Stream)"/> / the pack format documented there); the per-allele percent-rank table
/// (<c>percent_ranks.csv</c>, 83 MB, 6,417 allele columns) is likewise caller-supplied
/// (<see cref="LoadPercentRankTable(Stream)"/>). This keeps the existing
/// <see cref="OncologyAnalyzer.ClassifyBindingAffinity(double)"/> classification and defaults unchanged; the
/// neural predictor is strictly opt-in.
/// </para>
/// </summary>
public static class MhcflurryAffinityPredictor
{
    #region Constants (MHCflurry encoding + transform)

    /// <summary>
    /// MHCflurry amino-acid alphabet order. Source: <c>amino_acid.py</c> —
    /// <c>COMMON_AMINO_ACIDS</c> sorted, then <c>"X"</c> (Unknown) appended; the resulting
    /// <c>AMINO_ACIDS</c> order used to index <c>BLOSUM62_MATRIX</c> is <c>ACDEFGHIKLMNPQRSTVWYX</c>.
    /// </summary>
    public const string AminoAcidOrder = "ACDEFGHIKLMNPQRSTVWYX";

    /// <summary>Unknown / padding amino-acid character. Source: <c>EncodableSequences.unknown_character = "X"</c>.</summary>
    public const char UnknownAminoAcid = 'X';

    /// <summary>Vector-encoding width (20 amino acids + X). Source: <c>amino_acid.vector_encoding_length("BLOSUM62") == 21</c>.</summary>
    public const int EncodingWidth = 21;

    /// <summary>
    /// Maximum supported peptide length for the pan-allele peptide encoding. Source: <c>models_class1_pan</c>
    /// hyperparameter <c>peptide_encoding.max_length = 15</c>.
    /// </summary>
    public const int PeptideMaxLength = 15;

    /// <summary>
    /// Minimum supported peptide length for the <c>left_pad_centered_right_pad</c> encoding. Source:
    /// <c>encodable_sequences.py</c> — "We arbitrarily set a minimum length of 5" for this alignment method.
    /// </summary>
    public const int PeptideMinLength = 5;

    /// <summary>Length of an MHC pseudosequence in the bundled table (residues). Source: <c>allele_sequences.csv</c> (all rows length 37).</summary>
    public const int PseudosequenceLength = 37;

    /// <summary>
    /// Flattened peptide-encoding length: 3 × <see cref="PeptideMaxLength"/> × <see cref="EncodingWidth"/> = 945.
    /// Source: <c>left_pad_centered_right_pad</c> produces <c>3 × max_length</c> positions, each a 21-vector.
    /// </summary>
    public const int PeptideFlatLength = 3 * PeptideMaxLength * EncodingWidth;

    /// <summary>Flattened allele-encoding length: 37 × 21 = 777. Source: <c>AlleleEncoding.allele_representations</c> flattened.</summary>
    public const int AlleleFlatLength = PseudosequenceLength * EncodingWidth;

    /// <summary>Network input width = peptide-flat ‖ allele-flat = 945 + 777 = 1722. Source: <c>make_network</c> concatenate.</summary>
    public const int NetworkInputLength = PeptideFlatLength + AlleleFlatLength;

    /// <summary>
    /// IC50 ceiling used in the regression-target transform. Source: <c>regression_target.to_ic50</c>:
    /// <c>ic50 = max_ic50 ** (1 - x)</c> with <c>max_ic50 = 50000.0</c>.
    /// </summary>
    public const double MaxIc50Nm = 50000.0;

    private const string PseudosequenceResourceName =
        "Seqeron.Genomics.Oncology.Resources.mhcflurry.allele_sequences.csv";

    // Weight-pack binary format magic + version. See LoadWeightPack for the layout.
    private static readonly byte[] WeightPackMagic = "MHCF"u8.ToArray();
    private const int WeightPackVersion = 1;

    // Topology codes in the weight pack (mirrors MHCflurry hyperparameter "topology").
    private const int TopologyFeedforward = 0;          // make_network: densenet_layers = None
    private const int TopologyWithSkipConnections = 1;  // make_network: densenet topology

    #endregion

    #region BLOSUM62 (amino_acid.py, order ACDEFGHIKLMNPQRSTVWYX)

    // BLOSUM62_MATRIX from mhcflurry/amino_acid.py, re-indexed to AminoAcidOrder. Row i = encoding vector for
    // residue AminoAcidOrder[i]. The X row is all-zero except the X column (=1), and all other rows have 0 in
    // the X column (per the source matrix).
    private static readonly sbyte[][] Blosum62 = BuildBlosum62();

    // The 20 x 20 block is the canonical SubstitutionMatrix.Blosum62 (cell-for-cell pinned by Blosum62_CopiesInventory_WP97_Tests; 400/400 cells also
    // against tools/review/oracles/B26/mhc_nn_oracle.py blosum); the X row / column is mhcflurry's own one-hot padding, not the NCBI X scores.
    private static sbyte[][] BuildBlosum62()
    {
        var table = new sbyte[AminoAcidOrder.Length][];
        for (int i = 0; i < table.Length; i++)
        {
            table[i] = new sbyte[AminoAcidOrder.Length];
            for (int j = 0; j < table.Length; j++)
            {
                int cell;
                if (i == table.Length - 1 || j == table.Length - 1)
                    cell = i == j ? 1 : 0;
                else
                    cell = SubstitutionMatrix.Blosum62.GetScore(AminoAcidOrder[i], AminoAcidOrder[j]);
                table[i][j] = (sbyte)cell;
            }
        }

        return table;
    }

    private static readonly int[] AminoAcidIndex = BuildAminoAcidIndex();

    private static int[] BuildAminoAcidIndex()
    {
        // Map ASCII upper/lower-case letters to the row index in AminoAcidOrder; unmapped -> X index.
        int xIndex = AminoAcidOrder.IndexOf(UnknownAminoAcid);
        var map = new int[128];
        Array.Fill(map, xIndex);
        for (int i = 0; i < AminoAcidOrder.Length; i++)
        {
            char c = AminoAcidOrder[i];
            map[char.ToUpperInvariant(c)] = i;
            map[char.ToLowerInvariant(c)] = i;
        }
        return map;
    }

    private static int IndexOfResidue(char residue)
    {
        // Non-canonical / out-of-range residues are treated as X, mirroring
        // EncodableSequences with allow_unsupported_amino_acids and the X fallback for alleles.
        return residue < 128 ? AminoAcidIndex[residue] : AminoAcidIndex[UnknownAminoAcid];
    }

    /// <summary>The 20 standard amino acids the MHCflurry predictor accepts in a peptide (regex <c>^[ACDEFGHIKLMNPQRSTVWY]+$</c> after upper-casing).</summary>
    private static bool IsStandardResidue(char residue) =>
        residue < 128 && AminoAcidIndex[residue] != AminoAcidIndex[UnknownAminoAcid];

    /// <summary>A letter of the 21-symbol alphabet <see cref="AminoAcidOrder"/> (20 amino acids + X), either case.</summary>
    private static bool IsAlphabetResidue(char residue) =>
        IsStandardResidue(residue) || char.ToUpperInvariant(residue) == UnknownAminoAcid;

    /// <summary>
    /// True when <paramref name="peptide"/> is accepted by the MHCflurry <c>Class1AffinityPredictor</c> pan-allele
    /// models: length in [<see cref="PeptideMinLength"/>, <see cref="PeptideMaxLength"/>] (the intersection of the
    /// networks' <c>supported_peptide_lengths</c>, (5, 15) for <c>models_class1_pan</c> 20200610) and only the 20
    /// standard amino acids (either case). Source: <c>class1_affinity_predictor.predict_to_dataframe</c> — a
    /// peptide outside the length range or matching anything but <c>^[ACDEFGHIKLMNPQRSTVWY]+$</c> after
    /// <c>.str.upper()</c> raises <c>ValueError</c> (<c>throw=True</c>) or yields NaN (<c>throw=False</c>); in
    /// particular <c>X</c>, <c>*</c>, <c>B</c>, <c>J</c>, <c>O</c>, <c>U</c>, <c>Z</c> are rejected.
    /// </summary>
    /// <param name="peptide">The peptide to test (null is not supported).</param>
    public static bool IsSupportedPeptide(string? peptide)
    {
        if (peptide is null || peptide.Length < PeptideMinLength || peptide.Length > PeptideMaxLength)
        {
            return false;
        }
        foreach (char residue in peptide)
        {
            if (!IsStandardResidue(residue))
            {
                return false;
            }
        }
        return true;
    }

    private static void RequireSupportedPeptide(string peptide, string paramName)
    {
        RequirePeptideLength(peptide);
        for (int i = 0; i < peptide.Length; i++)
        {
            if (!IsStandardResidue(peptide[i]))
            {
                throw new ArgumentException(
                    $"Peptide residue '{peptide[i]}' at position {i} is not one of the 20 standard amino acids " +
                    "(ACDEFGHIKLMNPQRSTVWY). MHCflurry's Class1AffinityPredictor rejects non-standard residues " +
                    "(ValueError / NaN) instead of scoring them; EncodePeptide alone is the lenient X-fallback encoder.",
                    paramName);
            }
        }
    }

    private static void RequirePeptideLength(string peptide)
    {
        if (peptide.Length < PeptideMinLength || peptide.Length > PeptideMaxLength)
        {
            throw new ArgumentOutOfRangeException(
                nameof(peptide), peptide.Length,
                $"Peptide length must be in [{PeptideMinLength}, {PeptideMaxLength}] for the MHCflurry pan-allele encoding.");
        }
    }

    private static void RequireValidPseudosequence(string pseudosequence, string paramName)
    {
        if (pseudosequence.Length != PseudosequenceLength)
        {
            throw new ArgumentException(
                $"An MHCflurry pseudosequence has exactly {PseudosequenceLength} residues (got {pseudosequence.Length}).",
                paramName);
        }
        for (int i = 0; i < pseudosequence.Length; i++)
        {
            if (!IsAlphabetResidue(pseudosequence[i]))
            {
                throw new ArgumentException(
                    $"Pseudosequence residue '{pseudosequence[i]}' at position {i} is not in the MHCflurry alphabet " +
                    $"{AminoAcidOrder}.",
                    paramName);
            }
        }
    }

    #endregion

    #region Pseudosequence table (bundled, Apache-2.0)

    private static readonly Lazy<IReadOnlyDictionary<string, string>> PseudosequenceTable =
        new(LoadPseudosequenceTable);

    /// <summary>
    /// Loads the bundled MHCflurry allele → 37-residue pseudosequence table (release 20200610), parsing the
    /// embedded <c>allele_sequences.csv</c> (comment header lines beginning with <c>#</c> are skipped). Apache-2.0;
    /// see <c>Resources/MHCFLURRY_NOTICE.txt</c>.
    /// </summary>
    /// <returns>A read-only map from MHCflurry allele name (e.g. <c>HLA-A*02:01</c>) to its pseudosequence.</returns>
    public static IReadOnlyDictionary<string, string> GetAllelePseudosequences() => PseudosequenceTable.Value;

    /// <summary>
    /// Gets the 37-residue MHC pseudosequence for <paramref name="allele"/> from the bundled table.
    /// </summary>
    /// <param name="allele">
    /// MHCflurry allele name exactly as keyed in the table (e.g. <c>HLA-A*02:01</c>). This is an exact-key lookup:
    /// MHCflurry's <c>normalize_allele_name</c> (<c>HLA-A0201</c>, <c>A*02:01</c>, <c>HLA-A*02:01:01</c> →
    /// <c>HLA-A*02:01</c>) is a separate step that lives in the model-directory entry point
    /// (MHC-WEIGHTS-001 <c>MhcflurryWeightPack.NormalizeAlleleName</c>), not in this table lookup.
    /// </param>
    /// <returns>The 37-residue pseudosequence.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="allele"/> is null.</exception>
    /// <exception cref="KeyNotFoundException">The allele is not present in the bundled table.</exception>
    public static string GetPseudosequence(string allele)
    {
        ArgumentNullException.ThrowIfNull(allele);
        if (!PseudosequenceTable.Value.TryGetValue(allele, out string? seq))
        {
            throw new KeyNotFoundException(
                $"Allele '{allele}' is not in the bundled MHCflurry pseudosequence table. " +
                "Use the exact MHCflurry allele name (e.g. 'HLA-A*02:01').");
        }
        return seq;
    }

    private static IReadOnlyDictionary<string, string> LoadPseudosequenceTable()
    {
        var asm = typeof(MhcflurryAffinityPredictor).Assembly;
        using Stream stream = asm.GetManifestResourceStream(PseudosequenceResourceName)
            ?? throw new InvalidOperationException(
                $"Bundled MHCflurry pseudosequence resource '{PseudosequenceResourceName}' was not found.");
        using var reader = new StreamReader(stream);

        var table = new Dictionary<string, string>(StringComparer.Ordinal);
        bool headerSeen = false;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }
            int comma = line.IndexOf(',');
            if (comma <= 0)
            {
                continue;
            }
            string key = line[..comma];
            string value = line[(comma + 1)..].Trim();
            if (!headerSeen)
            {
                // The first non-comment line is the "allele,sequence" header.
                headerSeen = true;
                if (string.Equals(key, "allele", StringComparison.OrdinalIgnoreCase))
                {
                    continue;
                }
            }
            table[key] = value;
        }
        // A genuinely read-only view: the cached dictionary must not be mutable through a cast by a caller.
        return new ReadOnlyDictionary<string, string>(table);
    }

    #endregion

    #region Encoders (encodable_sequences.py / allele_encoding.py)

    /// <summary>
    /// Encodes a peptide into the flattened BLOSUM62 <c>left_pad_centered_right_pad</c> representation used by
    /// the pan-allele network: three copies of the peptide at <see cref="PeptideMaxLength"/> positions —
    /// left-aligned, centred, right-aligned — each residue a 21-wide BLOSUM62 vector, in row-major
    /// (position, channel) order, giving <see cref="PeptideFlatLength"/> values. Padding positions use the X
    /// (all-but-X-zero) vector. Source: <c>encodable_sequences.py</c> (<c>left_pad_centered_right_pad</c>) +
    /// <c>amino_acid.fixed_vectors_encoding</c>. Residues are matched case-insensitively
    /// (<c>AMINO_ACID_INDEX</c> holds both cases); any other character becomes the X vector, i.e. this is the
    /// <c>allow_unsupported_amino_acids=True</c> encoder — it never rejects a letter. The prediction entry points
    /// are stricter (<see cref="IsSupportedPeptide"/>).
    /// </summary>
    /// <param name="peptide">Peptide sequence (length in [<see cref="PeptideMinLength"/>, <see cref="PeptideMaxLength"/>]).</param>
    /// <returns>A <see cref="PeptideFlatLength"/>-length vector of BLOSUM62 values.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The peptide length is unsupported by this encoding.</exception>
    public static double[] EncodePeptide(string peptide)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        RequirePeptideLength(peptide);
        int len = peptide.Length;

        // Index-encode the peptide first.
        Span<int> idx = stackalloc int[len];
        for (int i = 0; i < len; i++)
        {
            idx[i] = IndexOfResidue(peptide[i]);
        }
        int xIdx = AminoAcidIndex[UnknownAminoAcid];

        // Build a (3*max_length) integer layout filled with X, then place the three copies.
        int positions = 3 * PeptideMaxLength;
        Span<int> layout = stackalloc int[positions];
        for (int i = 0; i < positions; i++)
        {
            layout[i] = xIdx;
        }

        // Block 0 [0, max_length): left-aligned  -> result[:length]
        for (int i = 0; i < len; i++)
        {
            layout[i] = idx[i];
        }
        // Block 2 [2*max_length, 3*max_length): right-aligned -> result[-length:] (of the WHOLE 3*max_length array)
        for (int i = 0; i < len; i++)
        {
            layout[positions - len + i] = idx[i];
        }
        // Block 1 [max_length, 2*max_length): centred. center_left_padding = floor((max_length - length)/2);
        // offset = max_length + center_left_padding.
        int centerLeftPadding = (PeptideMaxLength - len) / 2; // floor for non-negative
        int centerOffset = PeptideMaxLength + centerLeftPadding;
        for (int i = 0; i < len; i++)
        {
            layout[centerOffset + i] = idx[i];
        }

        // Vector-encode the integer layout via BLOSUM62.
        var result = new double[PeptideFlatLength];
        int w = 0;
        for (int p = 0; p < positions; p++)
        {
            sbyte[] row = Blosum62[layout[p]];
            for (int c = 0; c < EncodingWidth; c++)
            {
                result[w++] = row[c];
            }
        }
        return result;
    }

    /// <summary>
    /// Encodes an MHC allele pseudosequence into the flattened BLOSUM62 representation (37×21 =
    /// <see cref="AlleleFlatLength"/> values, position-major). Source: <c>allele_encoding.py</c>
    /// (<c>allele_representations</c>) + <c>amino_acid.fixed_vectors_encoding</c>.
    /// </summary>
    /// <param name="pseudosequence">The allele's pseudosequence (typically <see cref="PseudosequenceLength"/> residues).</param>
    /// <returns>A vector of length <c>pseudosequence.Length × 21</c> of BLOSUM62 values.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="pseudosequence"/> is null.</exception>
    public static double[] EncodePseudosequence(string pseudosequence)
    {
        ArgumentNullException.ThrowIfNull(pseudosequence);
        var result = new double[pseudosequence.Length * EncodingWidth];
        int w = 0;
        foreach (char residue in pseudosequence)
        {
            sbyte[] row = Blosum62[IndexOfResidue(residue)];
            for (int c = 0; c < EncodingWidth; c++)
            {
                result[w++] = row[c];
            }
        }
        return result;
    }

    #endregion

    #region Network forward pass + weight pack

    /// <summary>
    /// A single MHCflurry feed-forward affinity network: an ordered list of dense layers operating on the
    /// 1722-wide peptide‖allele input. All hidden layers use <c>tanh</c>; the final (single-unit) layer uses
    /// <c>sigmoid</c>; the [0,1] output is converted to IC50(nM). Supports both MHCflurry topologies
    /// (<c>feedforward</c> and <c>with-skip-connections</c>). The activations are fixed because the weight pack does
    /// not store them: all ten <c>models_class1_pan</c> (20200610) members have <c>activation = tanh</c>,
    /// <c>output_activation = sigmoid</c>, no batch normalisation, no locally-connected / peptide-dense / allele-dense
    /// layers and <c>Dropout(0.5)</c> layers, which Keras applies as the identity at inference (and which therefore
    /// have no counterpart here). An instance is immutable after loading and safe to share between threads.
    /// </summary>
    public sealed class Network
    {
        private readonly DenseLayer[] _layers;
        private readonly bool _withSkipConnections;

        internal Network(DenseLayer[] layers, bool withSkipConnections)
        {
            _layers = layers;
            _withSkipConnections = withSkipConnections;
        }

        /// <summary>Number of dense layers (hidden layers + the single output layer).</summary>
        public int LayerCount => _layers.Length;

        /// <summary>
        /// Runs the forward pass on a pre-concatenated <see cref="NetworkInputLength"/>-wide input and returns
        /// the raw network output in [0,1] (before the IC50 transform). The hidden layers apply <c>tanh</c>; the
        /// output layer applies <c>sigmoid</c>. For <c>with-skip-connections</c> the i-th hidden layer (i ≥ 1)
        /// receives <c>concat(input[i-1], input[i])</c> where the tracked inputs are the merged input followed by
        /// each hidden activation (MHCflurry <c>make_network</c>: <c>densenet_layers[-2:]</c>); the output layer
        /// has no skip. Source: <c>class1_neural_network.make_network</c>.
        /// </summary>
        /// <param name="input">The concatenated peptide‖allele input (length <see cref="NetworkInputLength"/>).</param>
        /// <returns>The raw sigmoid output in [0,1].</returns>
        public double ForwardRaw(ReadOnlySpan<double> input)
        {
            if (input.Length != NetworkInputLength)
            {
                throw new ArgumentException(
                    $"Network input length must be {NetworkInputLength}.", nameof(input));
            }

            int hiddenCount = _layers.Length - 1;

            if (!_withSkipConnections)
            {
                double[] current = input.ToArray();
                for (int li = 0; li < hiddenCount; li++)
                {
                    current = _layers[li].Apply(current, Activation.Tanh);
                }
                double[] outVec = _layers[hiddenCount].Apply(current, Activation.Sigmoid);
                return outVec[0];
            }

            // with-skip-connections: track the inputs that were fed to each dense layer.
            // appended[0] = merged input; appended[k] = activation of hidden layer k-1.
            var appended = new List<double[]>(hiddenCount + 1);
            double[] merged = input.ToArray();
            double[] cur = merged;
            for (int li = 0; li < hiddenCount; li++)
            {
                appended.Add(cur);
                double[] layerInput = appended.Count > 1
                    ? Concat(appended[^2], appended[^1])
                    : appended[0];
                cur = _layers[li].Apply(layerInput, Activation.Tanh);
            }
            double[] output = _layers[hiddenCount].Apply(cur, Activation.Sigmoid);
            return output[0];
        }

        /// <summary>
        /// Predicts the IC50 (nM) for the given peptide / allele-pseudosequence: encodes, runs the forward pass,
        /// then applies <c>IC50 = 50000^(1 − output)</c> (<see cref="ToIc50"/>). The inputs are validated exactly as
        /// in <see cref="PredictIc50WithPseudosequence"/>.
        /// </summary>
        /// <param name="peptide">Peptide sequence (20 standard residues, length 5–15).</param>
        /// <param name="pseudosequence">Allele pseudosequence (37 residues of <see cref="AminoAcidOrder"/>).</param>
        /// <returns>The predicted IC50 in nM.</returns>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentOutOfRangeException">The peptide length is outside [5, 15].</exception>
        /// <exception cref="ArgumentException">The peptide has a non-standard residue or the pseudosequence is malformed.</exception>
        public double PredictIc50(string peptide, string pseudosequence)
        {
            ArgumentNullException.ThrowIfNull(peptide);
            ArgumentNullException.ThrowIfNull(pseudosequence);
            return ToIc50(ForwardRaw(BuildNetworkInput(peptide, pseudosequence)));
        }
    }

    private static double[] Concat(double[] a, double[] b)
    {
        var result = new double[a.Length + b.Length];
        Array.Copy(a, 0, result, 0, a.Length);
        Array.Copy(b, 0, result, a.Length, b.Length);
        return result;
    }

    /// <summary>
    /// Validates and encodes one (peptide, pseudosequence) pair into the 1722-wide network input
    /// (<c>concatenate([peptide_flat, allele_flat])</c>). Prediction entry points accept only what
    /// <c>Class1AffinityPredictor.predict</c> accepts: a peptide of 5–15 standard residues and a 37-residue allele
    /// pseudosequence.
    /// </summary>
    private static double[] BuildNetworkInput(string peptide, string pseudosequence)
    {
        RequireSupportedPeptide(peptide, nameof(peptide));
        RequireValidPseudosequence(pseudosequence, nameof(pseudosequence));
        return Concat(EncodePeptide(peptide), EncodePseudosequence(pseudosequence));
    }

    internal enum Activation
    {
        Tanh,
        Sigmoid,
    }

    internal sealed class DenseLayer
    {
        // Kernel stored row-major as [inDim][outDim]; bias length outDim. Matches Keras Dense:
        // output[j] = sum_i input[i] * kernel[i, j] + bias[j].
        private readonly float[] _kernel;
        private readonly float[] _bias;
        private readonly int _inDim;
        private readonly int _outDim;

        internal DenseLayer(float[] kernel, float[] bias, int inDim, int outDim)
        {
            _kernel = kernel;
            _bias = bias;
            _inDim = inDim;
            _outDim = outDim;
        }

        internal double[] Apply(double[] input, Activation activation)
        {
            if (input.Length != _inDim)
            {
                throw new ArgumentException(
                    $"Dense layer expected input length {_inDim} but got {input.Length}.", nameof(input));
            }
            var output = new double[_outDim];
            for (int j = 0; j < _outDim; j++)
            {
                output[j] = _bias[j];
            }
            for (int i = 0; i < _inDim; i++)
            {
                double xi = input[i];
                if (xi == 0.0)
                {
                    continue;
                }
                int rowBase = i * _outDim;
                for (int j = 0; j < _outDim; j++)
                {
                    output[j] += xi * _kernel[rowBase + j];
                }
            }
            for (int j = 0; j < _outDim; j++)
            {
                output[j] = activation == Activation.Tanh
                    ? Math.Tanh(output[j])
                    : StatisticsHelper.Sigmoid(output[j]);
            }
            return output;
        }

    }

    /// <summary>
    /// Converts a network output in [0,1] to an IC50 in nM via the MHCflurry regression-target transform
    /// <c>IC50 = 50000^(1 − x)</c>. Source: <c>regression_target.to_ic50</c> (<c>max_ic50 ** (1.0 - x)</c>; unlike
    /// its inverse <c>from_ic50</c> it does not clip).
    /// </summary>
    /// <param name="output">The raw sigmoid output in [0,1].</param>
    /// <returns>The IC50 in nM.</returns>
    public static double ToIc50(double output) => Math.Pow(MaxIc50Nm, 1.0 - output);

    // Largest layer width accepted by the loader (real models: 1978 x 1024). Bounds the allocation a corrupt header
    // can request; the data itself is read incrementally (see ReadFloats), so a lying header on a short stream never
    // allocates more than about twice the bytes that were actually present.
    private const int MaxDenseDimension = 1 << 20;
    private const long MaxKernelElements = 1L << 28; // 1 GiB of float32; the largest real kernel is 1722 x 1024
    private const int FloatsPerReadChunk = 1 << 16;

    /// <summary>
    /// Loads an MHCflurry weight pack (an ensemble of pan-allele affinity networks) from a binary stream.
    /// <para>
    /// <b>Pack format</b> (little-endian): magic <c>"MHCF"</c> (4 bytes); int32 version (=1); int32 networkCount;
    /// then, per network: int32 topology (0 = feedforward, 1 = with-skip-connections); int32 denseLayerCount
    /// (hidden layers + output); then, per dense layer: int32 inDim, int32 outDim, then <c>inDim×outDim</c>
    /// float32 kernel values (row-major), then <c>outDim</c> float32 bias values. The first network's first
    /// hidden layer must have <c>inDim == </c><see cref="NetworkInputLength"/>. This format is produced from the
    /// MHCflurry <c>models_class1_pan</c> <c>weights_*.npz</c> dense kernels/biases (the empty embedding array is
    /// dropped because the allele pseudosequence is supplied via <see cref="EncodePseudosequence"/>).
    /// Bytes after the last network are not interpreted (the MHC-WEIGHTS-001 writer may append a checksum trailer).
    /// </para>
    /// <para>
    /// <b>Validation</b> (every violation is an <see cref="InvalidDataException"/>; nothing is allocated from a
    /// header field before it is checked): the layer chain must be shape-consistent for the topology
    /// (feedforward: <c>inDim[i] = outDim[i-1]</c>; skip: <c>inDim[1] = inDim[0] + outDim[0]</c>,
    /// <c>inDim[i] = outDim[i-2] + outDim[i-1]</c>, the output layer has no skip so its <c>inDim = outDim</c> of the
    /// last hidden layer), the output layer has one unit, the first layer takes <see cref="NetworkInputLength"/>
    /// inputs, no dimension exceeds 2<sup>20</sup> (nor a kernel 2<sup>28</sup> values), and every weight and bias is finite. Reads are exact
    /// (<see cref="Stream.ReadExactly(Span{byte})"/>), so streams that return short reads (network, gzip) work.
    /// </para>
    /// </summary>
    /// <param name="stream">The weight-pack stream.</param>
    /// <returns>The ensemble of networks (in pack order).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="stream"/> is null.</exception>
    /// <exception cref="InvalidDataException">The stream is not a valid weight pack.</exception>
    public static IReadOnlyList<Network> LoadWeightPack(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        try
        {
            return ReadWeightPack(stream);
        }
        catch (EndOfStreamException)
        {
            throw new InvalidDataException("Unexpected end of weight pack.");
        }
    }

    private static List<Network> ReadWeightPack(Stream stream)
    {
        Span<byte> magic = stackalloc byte[4];
        stream.ReadExactly(magic);
        if (!magic.SequenceEqual(WeightPackMagic))
        {
            throw new InvalidDataException("Not an MHCflurry weight pack (bad magic).");
        }
        int version = ReadInt32(stream);
        if (version != WeightPackVersion)
        {
            throw new InvalidDataException($"Unsupported MHCflurry weight-pack version {version} (expected {WeightPackVersion}).");
        }
        int networkCount = ReadInt32(stream);
        if (networkCount <= 0)
        {
            throw new InvalidDataException("Weight pack contains no networks.");
        }

        var networks = new List<Network>();
        var scratch = new byte[FloatsPerReadChunk * sizeof(float)];
        for (int n = 0; n < networkCount; n++)
        {
            int topology = ReadInt32(stream);
            if (topology != TopologyFeedforward && topology != TopologyWithSkipConnections)
            {
                throw new InvalidDataException($"Unknown topology code {topology} in weight pack.");
            }
            bool skip = topology == TopologyWithSkipConnections;
            int layerCount = ReadInt32(stream);
            if (layerCount < 2)
            {
                throw new InvalidDataException("A network must have at least one hidden layer plus an output layer.");
            }

            var layers = new List<DenseLayer>();
            var outDims = new List<int>();
            for (int li = 0; li < layerCount; li++)
            {
                int inDim = ReadInt32(stream);
                int outDim = ReadInt32(stream);
                if (inDim <= 0 || outDim <= 0 || inDim > MaxDenseDimension || outDim > MaxDenseDimension
                    || (long)inDim * outDim > MaxKernelElements)
                {
                    throw new InvalidDataException(
                        $"Invalid dense-layer dimensions {inDim}x{outDim} in weight pack " +
                        $"(each in [1, {MaxDenseDimension}], at most {MaxKernelElements} kernel values).");
                }
                bool isOutput = li == layerCount - 1;
                int expectedIn = ExpectedInputDimension(li, skip && !isOutput, outDims);
                if (inDim != expectedIn)
                {
                    throw new InvalidDataException(
                        $"Layer {li} input dimension {inDim} != expected {expectedIn} for the " +
                        $"{(skip ? "with-skip-connections" : "feedforward")} topology.");
                }
                if (isOutput && outDim != 1)
                {
                    throw new InvalidDataException($"The output layer must have one unit (got {outDim}).");
                }

                float[] kernel = ReadFloats(stream, (long)inDim * outDim, scratch);
                float[] bias = ReadFloats(stream, outDim, scratch);
                layers.Add(new DenseLayer(kernel, bias, inDim, outDim));
                outDims.Add(outDim);
            }
            networks.Add(new Network(layers.ToArray(), skip));
        }
        return networks;
    }

    // Input width of dense layer `index` from the widths of the layers before it (make_network wiring):
    // layer 0 reads the merged 1722-wide input; a skip hidden layer i >= 1 reads concat(input of layer i-1's
    // predecessor, output of layer i-1) = (merged 1722 for i == 1, else out[i-2]) + out[i-1]; every other layer
    // (feedforward layers, and the output layer of either topology) reads out[i-1] only.
    private static int ExpectedInputDimension(int index, bool concatenatesPrevious, List<int> outDims)
    {
        if (index == 0)
        {
            return NetworkInputLength;
        }
        if (!concatenatesPrevious)
        {
            return outDims[index - 1];
        }
        int beforePrevious = index == 1 ? NetworkInputLength : outDims[index - 2];
        return beforePrevious + outDims[index - 1];
    }

    private static int ReadInt32(Stream stream)
    {
        Span<byte> buf = stackalloc byte[sizeof(int)];
        stream.ReadExactly(buf);
        return BinaryPrimitives.ReadInt32LittleEndian(buf);
    }

    // Reads `count` little-endian float32 values. The destination grows geometrically only as bytes really arrive,
    // so a header that claims far more data than the stream holds cannot trigger a huge allocation.
    private static float[] ReadFloats(Stream stream, long count, byte[] scratch)
    {
        var result = new float[Math.Min(count, FloatsPerReadChunk)];
        long done = 0;
        while (done < count)
        {
            int take = (int)Math.Min(FloatsPerReadChunk, count - done);
            stream.ReadExactly(scratch.AsSpan(0, take * sizeof(float)));
            if (done + take > result.Length)
            {
                Array.Resize(ref result, (int)Math.Min(count, Math.Max(result.Length * 2L, done + take)));
            }
            for (int k = 0; k < take; k++)
            {
                float value = BinaryPrimitives.ReadSingleLittleEndian(scratch.AsSpan(k * sizeof(float)));
                if (!float.IsFinite(value))
                {
                    throw new InvalidDataException("Weight pack contains a non-finite (NaN/Infinity) weight.");
                }
                result[done + k] = value;
            }
            done += take;
        }
        return result;
    }

    #endregion

    #region Ensemble prediction + predict→classify chain

    /// <summary>
    /// Predicts the ensemble IC50 (nM) for a peptide / allele pair using an MHCflurry network ensemble: each
    /// network predicts an IC50, and the ensemble value is the <b>geometric mean</b> of the per-network IC50s
    /// (<c>exp(mean(log(ic50)))</c>), exactly as MHCflurry combines models with the default
    /// <c>centrality_measure="mean"</c> in log space (equivalently <c>IC50 = 50000^(1 − mean(raw outputs))</c>).
    /// Source: <c>class1_affinity_predictor.predict_to_dataframe</c> + <c>ensemble_centrality.py</c>.
    /// <para>
    /// Inputs are accepted exactly as <c>Class1AffinityPredictor.predict(throw=True)</c> accepts them: a peptide of
    /// 5–15 standard amino acids (upper or lower case; <see cref="IsSupportedPeptide"/>) and an allele present in the
    /// bundled table under its canonical MHCflurry name (<see cref="GetPseudosequence"/>). A peptide with a
    /// non-standard residue (<c>X</c>, <c>*</c>, <c>B</c>, ...) is rejected rather than scored through the
    /// <see cref="EncodePeptide"/> X fallback, because MHCflurry never returns a number for it.
    /// </para>
    /// </summary>
    /// <param name="networks">The network ensemble (from <see cref="LoadWeightPack(Stream)"/>).</param>
    /// <param name="peptide">Peptide sequence.</param>
    /// <param name="allele">MHCflurry allele name (looked up in the bundled pseudosequence table).</param>
    /// <returns>The ensemble IC50 in nM.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The ensemble is empty, or the peptide has a non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The peptide length is outside [5, 15].</exception>
    /// <exception cref="KeyNotFoundException">The allele is not in the bundled pseudosequence table.</exception>
    public static double PredictIc50(IReadOnlyList<Network> networks, string peptide, string allele)
    {
        ArgumentNullException.ThrowIfNull(networks);
        ArgumentNullException.ThrowIfNull(peptide);
        ArgumentNullException.ThrowIfNull(allele);
        string pseudosequence = GetPseudosequence(allele);
        return PredictIc50WithPseudosequence(networks, peptide, pseudosequence);
    }

    /// <summary>
    /// As <see cref="PredictIc50(IReadOnlyList{Network}, string, string)"/> but with a caller-supplied
    /// pseudosequence (bypassing the bundled allele table), for alleles not in the table or for testing. The
    /// pseudosequence must have exactly <see cref="PseudosequenceLength"/> residues of <see cref="AminoAcidOrder"/>
    /// (either case).
    /// </summary>
    /// <param name="networks">The network ensemble.</param>
    /// <param name="peptide">Peptide sequence (20 standard residues, length 5–15).</param>
    /// <param name="pseudosequence">Allele pseudosequence.</param>
    /// <returns>The ensemble IC50 in nM (geometric mean of the per-network IC50s).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// The ensemble is empty, the peptide has a non-standard residue, or the pseudosequence is not 37 residues of the alphabet.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">The peptide length is outside [5, 15].</exception>
    public static double PredictIc50WithPseudosequence(
        IReadOnlyList<Network> networks, string peptide, string pseudosequence)
    {
        ArgumentNullException.ThrowIfNull(networks);
        ArgumentNullException.ThrowIfNull(peptide);
        ArgumentNullException.ThrowIfNull(pseudosequence);
        if (networks.Count == 0)
        {
            throw new ArgumentException("The network ensemble is empty.", nameof(networks));
        }

        double[] merged = BuildNetworkInput(peptide, pseudosequence);

        double logSum = 0.0;
        for (int i = 0; i < networks.Count; i++)
        {
            double ic50 = ToIc50(networks[i].ForwardRaw(merged));
            logSum += Math.Log(ic50);
        }
        return Math.Exp(logSum / networks.Count);
    }

    /// <summary>
    /// End-to-end MHCflurry prediction → classification: predicts the ensemble IC50 with
    /// <see cref="PredictIc50(IReadOnlyList{Network}, string, string)"/> and classifies it into a
    /// <see cref="OncologyAnalyzer.BindingStrength"/> via the existing
    /// <see cref="OncologyAnalyzer.ClassifyBindingAffinity(double)"/> (strong &lt; 50 nM, weak &lt; 500 nM, both
    /// strict: exactly 50 nM is Weak and exactly 500 nM is NonBinder). The classification cutoffs and defaults are
    /// unchanged. The predicted IC50 is always inside [1, 50000] nM, so the classifier never rejects it.
    /// </summary>
    /// <param name="networks">The MHCflurry network ensemble.</param>
    /// <param name="peptide">Peptide sequence.</param>
    /// <param name="allele">MHCflurry allele name.</param>
    /// <returns>The predicted IC50 (nM) and its binding-strength classification.</returns>
    public static (double Ic50Nm, OncologyAnalyzer.BindingStrength Strength) PredictAndClassify(
        IReadOnlyList<Network> networks, string peptide, string allele)
    {
        double ic50 = PredictIc50(networks, peptide, allele);
        return (ic50, OncologyAnalyzer.ClassifyBindingAffinity(ic50));
    }

    #endregion

    #region Percent rank (class1_affinity_predictor.percentile_ranks / predict_to_dataframe)

    /// <summary>
    /// Loads the model release's per-allele percent-rank table (<c>percent_ranks.csv</c> of
    /// <c>models_class1_pan.selected.20200610</c>, 83 MB, 6,417 allele columns, 1,000 IC50 bin edges 1 .. 50,000 nM) from
    /// a stream. The file is the caller's data: nothing is bundled. The table is read and validated by
    /// <see cref="PercentRankTable.Read"/> (the one implementation of
    /// the transform), with the bundled <see cref="GetAllelePseudosequences"/> table as the allele → pseudosequence map,
    /// so that an allele without a column of its own is ranked with the column of an allele that has the identical
    /// pseudosequence, as <c>Class1AffinityPredictor.percent_rank_calibrated_allele</c> does (for example
    /// <c>HLA-A*24:02</c> uses <c>HLA-A*24:01</c>).
    /// <para>
    /// The stream is read as UTF-8 text and left open. Allele names are used exactly as written in the file and in the
    /// bundled table (<c>HLA-A*02:01</c>); like <see cref="PredictIc50(IReadOnlyList{Network}, string, string)"/> this
    /// does not apply MHCflurry's <c>normalize_allele_name</c> (the model-directory entry point of MHC-WEIGHTS-001
    /// does). Source: <c>class1_affinity_predictor.py</c> (<c>load</c>, <c>percentile_ranks</c>),
    /// <c>histogram_percent_rank_transform.py</c> (<c>from_series</c>: <c>cdf = series.values</c>,
    /// <c>bin_edges = series.index.values[1:-1]</c>), MHCflurry 2.0.6 / 2.5.45 (Apache-2.0).
    /// </para>
    /// </summary>
    /// <param name="percentRanksCsv">The <c>percent_ranks.csv</c> stream.</param>
    /// <returns>The percent-rank table.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="percentRanksCsv"/> is null.</exception>
    /// <exception cref="InvalidDataException">The file is empty, truncated or malformed (see <see cref="PercentRankTable.Read"/>).</exception>
    public static PercentRankTable LoadPercentRankTable(Stream percentRanksCsv)
    {
        ArgumentNullException.ThrowIfNull(percentRanksCsv);
        using var reader = new StreamReader(
            percentRanksCsv, System.Text.Encoding.UTF8, detectEncodingFromByteOrderMarks: true, bufferSize: 1 << 16, leaveOpen: true);
        return PercentRankTable.Read(reader, GetAllelePseudosequences());
    }

    /// <summary>
    /// The MHCflurry percent rank (0–100, lower = stronger binder) of an IC50 for an allele:
    /// <c>min(cdf[searchsorted(bin_edges, ic50)], 100)</c> with the allele's own CDF column or its equal-pseudosequence
    /// donor's (<c>Class1AffinityPredictor.percentile_ranks(affinities, allele=allele)</c>). <c>searchsorted</c> is a left
    /// insertion, so an IC50 exactly equal to a bin edge belongs to the lower interval; an IC50 below the first edge
    /// (1 nM; zero, negative or −∞ included) gets 0, an IC50 above the last edge (50,000 nM; +∞ included) gets the last
    /// cumulative value (100 up to float noise: 99.99999999999996 for <c>HLA-B*07:02</c> of the 2020 release), exactly the
    /// last edge gets the cumulative value before the last bin; NaN gives NaN. The percentile is a step function (no
    /// interpolation) of the IC50.
    /// <para>
    /// The result is the percentile MHCflurry reports in <c>prediction_percentile</c>; thresholds applied to it (for
    /// example <see cref="OncologyAnalyzer.ClassifyBindingRank"/>) remain the caller's choice.
    /// </para>
    /// </summary>
    /// <param name="percentRanks">The table from <see cref="LoadPercentRankTable(Stream)"/>.</param>
    /// <param name="ic50Nm">The IC50 in nM (any double; no range check, as in MHCflurry).</param>
    /// <param name="allele">The allele name exactly as in the file / bundled table (<c>HLA-A*02:01</c>).</param>
    /// <returns>The percent rank in [0, 100]; NaN for a NaN IC50.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="KeyNotFoundException">
    /// The allele has no column and no equal-pseudosequence donor (MHCflurry: <c>ValueError</c> with <c>throw=True</c>;
    /// <see cref="TryPredictPercentRank"/> is the <c>throw=False</c> variant).
    /// </exception>
    public static double PredictPercentRank(PercentRankTable percentRanks, double ic50Nm, string allele)
    {
        ArgumentNullException.ThrowIfNull(percentRanks);
        ArgumentNullException.ThrowIfNull(allele);
        return percentRanks.Transform(allele, ic50Nm);
    }

    /// <summary>
    /// The <c>throw=False</c> variant of <see cref="PredictPercentRank"/>: <see langword="false"/> and a NaN
    /// <paramref name="percentRank"/> (MHCflurry returns NaN and warns) for an allele without a transform.
    /// </summary>
    /// <param name="percentRanks">The table from <see cref="LoadPercentRankTable(Stream)"/>.</param>
    /// <param name="ic50Nm">The IC50 in nM.</param>
    /// <param name="allele">The allele name.</param>
    /// <param name="percentRank">The percent rank, or NaN when <see langword="false"/>.</param>
    /// <returns><see langword="true"/> when the allele has a transform (own or donor).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static bool TryPredictPercentRank(PercentRankTable percentRanks, double ic50Nm, string allele, out double percentRank)
    {
        ArgumentNullException.ThrowIfNull(percentRanks);
        ArgumentNullException.ThrowIfNull(allele);
        return percentRanks.TryTransform(allele, ic50Nm, out percentRank);
    }

    /// <summary>
    /// Ensemble IC50 and its percent rank for one peptide / allele pair, as the <c>prediction</c> and
    /// <c>prediction_percentile</c> columns of <c>Class1AffinityPredictor.predict_to_dataframe</c>: the percent rank is
    /// that of the <b>ensemble</b> (geometric-mean) IC50, not of a single network. The peptide and allele are handled
    /// exactly as in <see cref="PredictIc50(IReadOnlyList{Network}, string, string)"/>.
    /// </summary>
    /// <param name="networks">The network ensemble (from <see cref="LoadWeightPack(Stream)"/>).</param>
    /// <param name="percentRanks">The table from <see cref="LoadPercentRankTable(Stream)"/>.</param>
    /// <param name="peptide">Peptide sequence (5–15 standard residues).</param>
    /// <param name="allele">MHCflurry allele name exactly as keyed in the bundled table.</param>
    /// <returns>The ensemble IC50 (nM) and its percent rank.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The ensemble is empty, or the peptide has a non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The peptide length is outside [5, 15].</exception>
    /// <exception cref="KeyNotFoundException">
    /// The allele is not in the bundled pseudosequence table, or has no percent-rank transform (own or donor).
    /// </exception>
    public static (double Ic50Nm, double PercentRank) PredictIc50AndPercentRank(
        IReadOnlyList<Network> networks, PercentRankTable percentRanks, string peptide, string allele)
    {
        ArgumentNullException.ThrowIfNull(percentRanks);
        double ic50 = PredictIc50(networks, peptide, allele);
        return (ic50, PredictPercentRank(percentRanks, ic50, allele));
    }

    #endregion
}
