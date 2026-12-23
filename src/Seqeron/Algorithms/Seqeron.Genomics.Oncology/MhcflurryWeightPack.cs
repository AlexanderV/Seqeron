using System.Buffers.Binary;
using System.IO.Compression;
using System.Runtime.InteropServices;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Reader, converter and validator of released <b>MHCflurry</b> class-I pan-allele model directories
/// (<c>models_class1_pan.selected.20200610</c>) into the compact <c>MHCF</c> v1 weight pack that
/// <see cref="MhcflurryAffinityPredictor.LoadWeightPack(Stream)"/> loads, plus the allele-name, peptide, percent-rank
/// and presentation-combiner helpers that surround the predictor (unit MHC-WEIGHTS-001).
/// <para>
/// <b>What is read.</b> <c>manifest.csv</c> (<c>model_name,allele,config_json</c>), one NumPy <c>weights_&lt;model_name&gt;.npz</c> per model
/// (an uncompressed or deflated zip of <c>array_0 .. array_N</c> <c>.npy</c> members written by <c>numpy.savez</c>),
/// <c>allele_sequences.csv</c> (37-residue pseudosequences), <c>percent_ranks.csv</c> and <c>info.txt</c>
/// (MHCflurry <c>class1_affinity_predictor.py</c> / <c>common.py</c>; NumPy <c>.npy</c> format specification,
/// <c>numpy/lib/_format_impl.py</c>). The <c>.npz</c> reader needs neither TensorFlow, nor torch, nor pickle: an
/// object-dtype array (a pickle) is refused, only little-endian C-order <c>float32</c> arrays are accepted.
/// </para>
/// <para>
/// <b>What is refused.</b> Every hyperparameter or <c>network_json</c> layer that the pack cannot represent
/// (batch normalisation, ReLU or linear activations, locally connected / peptide / allele dense layers, a merge other
/// than concatenation, other peptide encodings, <c>Conv1D</c>, ...) raises <see cref="NotSupportedException"/> naming the
/// offending key, never a silently wrong conversion. The 2.3.0 weight release (torch <c>(out,in)</c> kernels,
/// 39-residue pseudosequences, <c>percent_ranks.json</c>) is detected and refused with a message naming "pack v2".
/// </para>
/// <para>
/// <b>Checksum trailer (ASM-1).</b> The pack body may be followed by a 36-byte trailer <c>"MHCS" ‖ SHA-256(body)</c>
/// (FIPS 180-4). It is the unit's own design; the unchanged <see cref="MhcflurryAffinityPredictor.LoadWeightPack(Stream)"/>
/// stops after the last network and ignores trailing bytes, so a checksummed pack stays loadable by it.
/// </para>
/// <para>
/// Research-grade, alpha, not for clinical or diagnostic use. Sources: O'Donnell TJ, Rubinsteyn A, Laserson U.
/// MHCflurry 2.0, Cell Syst 11(1):42-48.e7 (2020), https://doi.org/10.1016/j.cels.2020.06.010; MHCflurry 2.0.6 / 2.5.45
/// source (Apache-2.0); NumPy <c>.npy</c>/<c>.npz</c> format (<c>numpy/lib/_format_impl.py</c>); FIPS 180-4 SHA-256.
/// See <c>docs/Evidence/MHC-WEIGHTS-001-Evidence.md</c>.
/// </para>
/// </summary>
public static partial class MhcflurryWeightPack
{
    #region Constants

    private const int WeightPackVersion = 1;
    private const int TopologyFeedforward = 0;
    private const int TopologyWithSkipConnections = 1;

    private const int MaxNpyHeaderBytes = 1 << 20;
    private const long MaxNpyElements = 1L << 28;
    private const int MaxNpzMembers = 4096;

    /// <summary>The cleared allele-embedding array that heads every released pan model: shape <c>(0, 777)</c>.</summary>
    private const int EmbeddingWidth = 777;

    /// <summary>Embedding width of the 2.3.0 release (39-residue pseudosequence, 1764 = 945 + 819 inputs).</summary>
    private const int EmbeddingWidthRelease230 = 819;

    private const int InputWidthRelease230 = 1764;
    private const string PanAlleleName = "pan-class1";

    private static readonly byte[] NpyMagic = [0x93, (byte)'N', (byte)'U', (byte)'M', (byte)'P', (byte)'Y'];
    private static readonly byte[] PackMagic = "MHCF"u8.ToArray();
    private static readonly byte[] TrailerMagic = "MHCS"u8.ToArray();

    /// <summary>Length of the ASM-1 checksum trailer: <c>"MHCS"</c> (4) + SHA-256 (32).</summary>
    private const int TrailerLength = 36;

    private const string PackV2Hint =
        "This is the MHCflurry 2.3.0 weight release (torch (out,in) kernels, 39-residue pseudosequences, "
        + "percent_ranks.json); converting it needs pack v2, which this reader does not implement.";

    #endregion

    #region Public records

    /// <summary>A NumPy array read from a <c>.npy</c> member: <paramref name="Shape"/> and C-order float32 <paramref name="Data"/>.</summary>
    /// <param name="Shape">The array shape (a <c>(0,777)</c> array has an empty <paramref name="Data"/>).</param>
    /// <param name="Data">The values in C (row-major) order.</param>
    public sealed record NpyArray(int[] Shape, float[] Data);

    /// <summary>One row of <c>manifest.csv</c>.</summary>
    /// <param name="ModelName">The model name; the weights file is <c>weights_&lt;ModelName&gt;.npz</c>.</param>
    /// <param name="Allele">The allele column (<c>pan-class1</c> for the pan release).</param>
    /// <param name="ConfigJson">The <c>config_json</c> field (hyperparameters + <c>network_json</c>).</param>
    public sealed record ManifestEntry(string ModelName, string Allele, string ConfigJson);

    /// <summary>The validated architecture of one model.</summary>
    /// <param name="WithSkipConnections"><see langword="true"/> for <c>with-skip-connections</c>, <see langword="false"/> for <c>feedforward</c>.</param>
    /// <param name="HiddenLayerSizes"><c>hyperparameters.layer_sizes</c> in order.</param>
    public sealed record NetworkArchitecture(bool WithSkipConnections, IReadOnlyList<int> HiddenLayerSizes);

    /// <summary>One dense layer of a pack network: Keras <c>(in,out)</c> row-major kernel and its bias.</summary>
    /// <param name="InDim">Input width.</param>
    /// <param name="OutDim">Output width.</param>
    /// <param name="Kernel"><c>InDim × OutDim</c> float32 values, row-major.</param>
    /// <param name="Bias"><c>OutDim</c> float32 values.</param>
    public sealed record PackLayer(int InDim, int OutDim, float[] Kernel, float[] Bias);

    /// <summary>One network of a pack: its topology and its dense layers (hidden layers then the single output layer).</summary>
    /// <param name="WithSkipConnections">The topology flag.</param>
    /// <param name="Layers">The dense layers in forward order.</param>
    public sealed record PackNetwork(bool WithSkipConnections, IReadOnlyList<PackLayer> Layers);

    /// <summary>The outcome of <see cref="ConvertModelDirectory(string, Stream, bool)"/>.</summary>
    /// <param name="NetworkCount">Number of networks written.</param>
    /// <param name="Bytes">Bytes written to the destination (the trailer included).</param>
    /// <param name="BodySha256">Lower-case hex SHA-256 of the pack body (without the trailer).</param>
    /// <param name="ModelNames">The manifest model names in pack order.</param>
    /// <param name="Provenance">The <c>info.txt</c> key/value pairs of the directory (empty when absent).</param>
    public sealed record PackSummary(
        int NetworkCount,
        long Bytes,
        string BodySha256,
        IReadOnlyList<string> ModelNames,
        IReadOnlyDictionary<string, string> Provenance);

    /// <summary>The verdict of <see cref="ValidatePack(Stream)"/>.</summary>
    /// <param name="IsValid">Structure and (when present) checksum are intact.</param>
    /// <param name="NetworkCount">Declared number of networks (0 when the header is unreadable).</param>
    /// <param name="HasChecksum">A correct 36-byte <c>MHCS</c> trailer was found.</param>
    /// <param name="Error">The reason when <paramref name="IsValid"/> is <see langword="false"/>, else <see langword="null"/>.</param>
    public sealed record PackValidation(bool IsValid, int NetworkCount, bool HasChecksum, string? Error);

    #endregion

    #region NumPy .npy / .npz

    /// <summary>
    /// Reads a NumPy <c>.npz</c> archive written by <c>numpy.savez</c> / <c>savez_compressed</c> and returns its
    /// <c>array_0 .. array_{n-1}</c> members in index order (MHCflurry reads <c>array_%d</c> for <c>range(n)</c>,
    /// <c>common.py</c>). Stored and deflated members are both accepted (an <c>.npz</c> is a zip file; NumPy format
    /// specification). Members that are not named <c>array_&lt;i&gt;.npy</c> are ignored.
    /// </summary>
    /// <param name="npz">The archive stream.</param>
    /// <returns>The arrays in index order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="npz"/> is null.</exception>
    /// <exception cref="InvalidDataException">Not a zip, no <c>array_</c> member, an index gap or duplicate, or a malformed/unsupported member.</exception>
    public static IReadOnlyList<NpyArray> ReadNpz(Stream npz)
    {
        ArgumentNullException.ThrowIfNull(npz);
        try
        {
            using var archive = new ZipArchive(npz, ZipArchiveMode.Read, leaveOpen: true);
            SortedDictionary<int, ZipArchiveEntry> byIndex = IndexArrayMembers(archive);
            var arrays = new List<NpyArray>(byIndex.Count);
            foreach (KeyValuePair<int, ZipArchiveEntry> member in byIndex)
            {
                using Stream entry = member.Value.Open();
                arrays.Add(ReadNpy(entry));
            }
            return arrays;
        }
        catch (NotSupportedException ex)
        {
            throw new InvalidDataException("The .npz archive uses a zip feature that is not supported.", ex);
        }
    }

    private static SortedDictionary<int, ZipArchiveEntry> IndexArrayMembers(ZipArchive archive)
    {
        var byIndex = new SortedDictionary<int, ZipArchiveEntry>();
        foreach (ZipArchiveEntry entry in archive.Entries)
        {
            if (!TryParseArrayIndex(entry.FullName, out int index))
            {
                continue;
            }
            if (!byIndex.TryAdd(index, entry))
            {
                throw new InvalidDataException($"The .npz archive holds array_{index} more than once.");
            }
        }
        if (byIndex.Count == 0 || byIndex.Count > MaxNpzMembers)
        {
            throw new InvalidDataException("The .npz archive holds no array_<i>.npy member (not a numpy.savez weights file).");
        }
        int expected = 0;
        foreach (int index in byIndex.Keys)
        {
            if (index != expected)
            {
                throw new InvalidDataException(
                    $"The .npz archive members are not array_0..array_{byIndex.Count - 1}: array_{expected} is missing.");
            }
            expected++;
        }
        return byIndex;
    }

    private static bool TryParseArrayIndex(string memberName, out int index)
    {
        index = -1;
        const string prefix = "array_";
        const string suffix = ".npy";
        if (!memberName.StartsWith(prefix, StringComparison.Ordinal)
            || !memberName.EndsWith(suffix, StringComparison.Ordinal)
            || memberName.Length <= prefix.Length + suffix.Length)
        {
            return false;
        }
        ReadOnlySpan<char> digits = memberName.AsSpan(prefix.Length, memberName.Length - prefix.Length - suffix.Length);
        return digits.Length <= 6
            && int.TryParse(digits, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out index);
    }

    /// <summary>
    /// Reads one NumPy <c>.npy</c> array: magic <c>\x93NUMPY</c>, version 1.0 / 2.0 / 3.0 header
    /// (2-byte or 4-byte little-endian header length), the header dictionary
    /// <c>{'descr': '&lt;f4', 'fortran_order': False, 'shape': (...), }</c> and the C-order payload (NumPy format
    /// specification). Only little-endian <c>float32</c> C-order arrays are accepted (ASM-2: Fortran order and big-endian
    /// data are rejected rather than converted); an object dtype is a pickle and is never loaded.
    /// </summary>
    /// <param name="npy">The stream positioned at the magic string.</param>
    /// <returns>The shape and the values.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="npy"/> is null.</exception>
    /// <exception cref="InvalidDataException">Malformed header, unsupported dtype/order, or a payload shorter than the shape requires.</exception>
    public static NpyArray ReadNpy(Stream npy)
    {
        ArgumentNullException.ThrowIfNull(npy);
        try
        {
            string header = ReadNpyHeader(npy);
            int[] shape = ParseNpyHeader(header);
            long count = 1;
            foreach (int dimension in shape)
            {
                count *= dimension;
                if (count > MaxNpyElements)
                {
                    throw new InvalidDataException("The .npy array is larger than this reader accepts.");
                }
            }
            var data = new float[count];
            Span<byte> bytes = MemoryMarshal.AsBytes(data.AsSpan());
            npy.ReadExactly(bytes);
            if (!BitConverter.IsLittleEndian)
            {
                for (int i = 0; i < data.Length; i++)
                {
                    data[i] = BitConverter.Int32BitsToSingle(BinaryPrimitives.ReverseEndianness(BitConverter.SingleToInt32Bits(data[i])));
                }
            }
            return new NpyArray(shape, data);
        }
        catch (EndOfStreamException ex)
        {
            throw new InvalidDataException("Unexpected end of .npy data.", ex);
        }
    }

    private static string ReadNpyHeader(Stream npy)
    {
        Span<byte> prefix = stackalloc byte[8];
        npy.ReadExactly(prefix);
        if (!prefix[..NpyMagic.Length].SequenceEqual(NpyMagic))
        {
            throw new InvalidDataException("Not a NumPy .npy array (the first 6 bytes are not \\x93NUMPY).");
        }
        int major = prefix[6];
        uint headerLength;
        if (major == 1)
        {
            Span<byte> length = stackalloc byte[2];
            npy.ReadExactly(length);
            headerLength = BinaryPrimitives.ReadUInt16LittleEndian(length);
        }
        else if (major is 2 or 3)
        {
            Span<byte> length = stackalloc byte[4];
            npy.ReadExactly(length);
            headerLength = BinaryPrimitives.ReadUInt32LittleEndian(length);
        }
        else
        {
            throw new InvalidDataException($"Unsupported .npy format version {major}.{prefix[7]}.");
        }
        if (headerLength == 0 || headerLength > MaxNpyHeaderBytes)
        {
            throw new InvalidDataException($"Implausible .npy header length {headerLength}.");
        }
        var header = new byte[headerLength];
        npy.ReadExactly(header);
        return (major == 3 ? Encoding.UTF8 : Encoding.Latin1).GetString(header);
    }

    private static int[] ParseNpyHeader(string header)
    {
        Match descr = NpyDescrRegex().Match(header);
        Match fortran = NpyFortranRegex().Match(header);
        Match shape = NpyShapeRegex().Match(header);
        if (!descr.Success || !fortran.Success || !shape.Success)
        {
            throw new InvalidDataException("The .npy header lacks 'descr', 'fortran_order' or 'shape'.");
        }
        string dtype = descr.Groups["v"].Value;
        if (dtype != "<f4")
        {
            throw new InvalidDataException(
                $"Unsupported .npy dtype '{dtype}': only little-endian float32 '<f4' arrays are read (object dtype is a pickle and is never loaded).");
        }
        if (fortran.Groups["v"].Value == "True")
        {
            throw new InvalidDataException("Fortran-ordered .npy arrays are not supported (ASM-2).");
        }
        return ParseShape(shape.Groups["v"].Value);
    }

    private static int[] ParseShape(string shapeText)
    {
        var dimensions = new List<int>();
        foreach (string token in shapeText.Split(',', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries))
        {
            if (!int.TryParse(token, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int dimension))
            {
                throw new InvalidDataException($"Invalid .npy shape element '{token}'.");
            }
            dimensions.Add(dimension);
        }
        return [.. dimensions];
    }

    [GeneratedRegex(@"'descr'\s*:\s*'(?<v>[^']*)'", RegexOptions.CultureInvariant, matchTimeoutMilliseconds: 2000)]
    private static partial Regex NpyDescrRegex();

    [GeneratedRegex(@"'fortran_order'\s*:\s*(?<v>True|False)", RegexOptions.CultureInvariant, matchTimeoutMilliseconds: 2000)]
    private static partial Regex NpyFortranRegex();

    [GeneratedRegex(@"'shape'\s*:\s*\((?<v>[^)]*)\)", RegexOptions.CultureInvariant, matchTimeoutMilliseconds: 2000)]
    private static partial Regex NpyShapeRegex();

    #endregion

    #region CSV (RFC 4180) helper

    /// <summary>A small RFC 4180 record reader: quoted fields, doubled quotes, embedded commas and line breaks.</summary>
    private sealed class CsvRecordReader(TextReader reader)
    {
        private readonly StringBuilder _field = new();

        /// <summary>The next record, or <see langword="null"/> at the end; blank lines are returned as one empty field.</summary>
        internal string[]? ReadRecord()
        {
            if (reader.Peek() < 0)
            {
                return null;
            }
            var fields = new List<string>();
            _field.Clear();
            while (true)
            {
                int ch = reader.Read();
                if (ch < 0 || ch == '\n' || ch == '\r')
                {
                    if (ch == '\r' && reader.Peek() == '\n')
                    {
                        reader.Read();
                    }
                    break;
                }
                if (ch == ',')
                {
                    fields.Add(TakeField());
                }
                else if (ch == '"' && _field.Length == 0)
                {
                    ReadQuoted();
                }
                else
                {
                    _field.Append((char)ch);
                }
            }
            fields.Add(TakeField());
            return [.. fields];
        }

        /// <summary>The next record that is not blank, or <see langword="null"/> at the end.</summary>
        internal string[]? ReadNonBlankRecord()
        {
            string[]? record;
            while ((record = ReadRecord()) is not null)
            {
                if (record.Length > 1 || record[0].Length > 0)
                {
                    return record;
                }
            }
            return null;
        }

        private string TakeField()
        {
            string value = _field.ToString();
            _field.Clear();
            return value;
        }

        private void ReadQuoted()
        {
            while (true)
            {
                int ch = reader.Read();
                if (ch < 0)
                {
                    throw new InvalidDataException("Unterminated quoted CSV field.");
                }
                if (ch != '"')
                {
                    _field.Append((char)ch);
                }
                else if (reader.Peek() == '"')
                {
                    reader.Read();
                    _field.Append('"');
                }
                else
                {
                    return;
                }
            }
        }
    }

    private static int RequiredColumn(string[] header, string name, string file)
    {
        int index = Array.IndexOf(header, name);
        if (index < 0)
        {
            throw new InvalidDataException($"{file} header lacks the required column '{name}' (found: {string.Join(",", header)}).");
        }
        return index;
    }

    #endregion

    #region manifest.csv

    /// <summary>
    /// Reads <c>manifest.csv</c> (<c>model_name,allele,config_json</c>, RFC 4180 quoting as written by Python's
    /// <c>csv.writer</c>; MHCflurry <c>class1_affinity_predictor.py</c>). Extra columns (the 2026 <c>checkpoint_*</c>
    /// fields) are ignored. Rows keep their file order, which is the ensemble order.
    /// </summary>
    /// <param name="csv">The manifest text.</param>
    /// <returns>The entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="csv"/> is null.</exception>
    /// <exception cref="InvalidDataException">Missing header column, no rows, a short row, a blank model name or config, or a duplicate model name.</exception>
    public static IReadOnlyList<ManifestEntry> ReadManifest(TextReader csv)
    {
        ArgumentNullException.ThrowIfNull(csv);
        var reader = new CsvRecordReader(csv);
        string[] header = reader.ReadNonBlankRecord() ?? throw new InvalidDataException("manifest.csv is empty.");
        int nameColumn = RequiredColumn(header, "model_name", "manifest.csv");
        int alleleColumn = RequiredColumn(header, "allele", "manifest.csv");
        int configColumn = RequiredColumn(header, "config_json", "manifest.csv");

        var entries = new List<ManifestEntry>();
        var names = new HashSet<string>(StringComparer.Ordinal);
        string[]? row;
        while ((row = reader.ReadNonBlankRecord()) is not null)
        {
            if (row.Length < header.Length)
            {
                throw new InvalidDataException($"manifest.csv row {entries.Count + 1} has {row.Length} fields, the header has {header.Length}.");
            }
            string name = row[nameColumn].Trim();
            if (name.Length == 0 || !names.Add(name))
            {
                throw new InvalidDataException($"manifest.csv model_name '{name}' is blank or duplicated.");
            }
            if (string.IsNullOrWhiteSpace(row[configColumn]))
            {
                throw new InvalidDataException($"manifest.csv model '{name}' has a blank config_json.");
            }
            entries.Add(new ManifestEntry(name, row[alleleColumn].Trim(), row[configColumn]));
        }
        if (entries.Count == 0)
        {
            throw new InvalidDataException("manifest.csv lists no model.");
        }
        return entries;
    }

    #endregion

    #region Architecture validation

    /// <summary>
    /// Validates a manifest <c>config_json</c> against the architecture that the <c>MHCF</c> v1 pack represents and
    /// returns its topology and hidden sizes. Both <c>hyperparameters</c> and the Keras <c>network_json</c> are checked
    /// (MHCflurry <c>class1_neural_network.make_network</c>): <c>tanh</c> hidden layers, a single <c>sigmoid</c> output
    /// (<c>num_outputs = 1</c>), no batch normalisation, no locally connected / peptide / allele dense layers, merge by
    /// <c>concatenate</c> without activation, BLOSUM62 encodings with <c>left_pad_centered_right_pad</c> at
    /// <c>max_length 15</c>, topology <c>feedforward</c> or <c>with-skip-connections</c>. Dropout is identity at inference
    /// and is allowed. Optional hyperparameters that are absent take MHCflurry's defaults.
    /// </summary>
    /// <param name="configJson">The <c>config_json</c> field.</param>
    /// <returns>The validated architecture.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="configJson"/> is null.</exception>
    /// <exception cref="InvalidDataException">The text is not JSON, or <c>hyperparameters</c> / <c>network_json</c> / <c>topology</c> / <c>layer_sizes</c> is missing or malformed.</exception>
    /// <exception cref="NotSupportedException">Well-formed but not representable; the message names the offending key or layer.</exception>
    public static NetworkArchitecture ParseArchitecture(string configJson)
    {
        ArgumentNullException.ThrowIfNull(configJson);
        try
        {
            using JsonDocument document = JsonDocument.Parse(configJson);
            JsonElement root = document.RootElement;
            if (root.ValueKind != JsonValueKind.Object
                || !root.TryGetProperty("hyperparameters", out JsonElement hyperparameters)
                || hyperparameters.ValueKind != JsonValueKind.Object)
            {
                throw new InvalidDataException("config_json has no 'hyperparameters' object.");
            }
            if (!root.TryGetProperty("network_json", out JsonElement networkJson))
            {
                throw new InvalidDataException("config_json has no 'network_json'.");
            }

            NetworkArchitecture architecture = ParseHyperparameters(hyperparameters);
            ValidateNetworkJson(networkJson, architecture.HiddenLayerSizes);
            return architecture;
        }
        catch (JsonException ex)
        {
            throw new InvalidDataException("config_json is not valid JSON.", ex);
        }
    }

    private static NetworkArchitecture ParseHyperparameters(JsonElement hp)
    {
        string topology = RequiredString(hp, "topology");
        if (topology is not ("feedforward" or "with-skip-connections"))
        {
            throw new NotSupportedException(
                $"hyperparameters.topology = \"{topology}\" is not supported (feedforward / with-skip-connections only).");
        }
        int[] layerSizes = RequiredIntArray(hp, "layer_sizes");
        if (layerSizes.Length == 0)
        {
            throw new NotSupportedException("hyperparameters.layer_sizes is empty: the pack needs at least one hidden layer.");
        }

        RejectUnlessEqual(hp, "activation", "tanh");
        RejectUnlessEqual(hp, "output_activation", "sigmoid");
        RejectUnlessEqual(hp, "peptide_allele_merge_method", "concatenate");
        RejectUnlessEqual(hp, "peptide_allele_merge_activation", string.Empty);
        RejectUnlessEqual(hp, "allele_amino_acid_encoding", "BLOSUM62");
        RejectNonEmpty(hp, "locally_connected_layers");
        RejectNonEmpty(hp, "peptide_dense_layer_sizes");
        RejectNonEmpty(hp, "allele_dense_layer_sizes");
        if (hp.TryGetProperty("batch_normalization", out JsonElement batchNorm) && batchNorm.ValueKind != JsonValueKind.False)
        {
            throw new NotSupportedException($"hyperparameters.batch_normalization = {batchNorm.GetRawText()}: the pack has no gamma/beta/mean/variance.");
        }
        if (hp.TryGetProperty("num_outputs", out JsonElement outputs) && !(outputs.ValueKind == JsonValueKind.Number && outputs.TryGetInt32(out int n) && n == 1))
        {
            throw new NotSupportedException($"hyperparameters.num_outputs = {outputs.GetRawText()}: the pack has a single sigmoid output.");
        }
        if (hp.TryGetProperty("peptide_encoding", out JsonElement encoding))
        {
            ValidatePeptideEncoding(encoding);
        }
        return new NetworkArchitecture(topology == "with-skip-connections", layerSizes);
    }

    private static void ValidatePeptideEncoding(JsonElement encoding)
    {
        if (encoding.ValueKind != JsonValueKind.Object)
        {
            throw new InvalidDataException("hyperparameters.peptide_encoding is not an object.");
        }
        RejectUnlessEqual(encoding, "alignment_method", "left_pad_centered_right_pad", "peptide_encoding.");
        RejectUnlessEqual(encoding, "vector_encoding_name", "BLOSUM62", "peptide_encoding.");
        if (encoding.TryGetProperty("max_length", out JsonElement maxLength)
            && !(maxLength.ValueKind == JsonValueKind.Number && maxLength.TryGetInt32(out int value) && value == MhcflurryAffinityPredictor.PeptideMaxLength))
        {
            throw new NotSupportedException(
                $"hyperparameters.peptide_encoding.max_length = {maxLength.GetRawText()}: only {MhcflurryAffinityPredictor.PeptideMaxLength} (945-wide peptide block) is supported.");
        }
    }

    private static string RequiredString(JsonElement element, string key)
    {
        if (!element.TryGetProperty(key, out JsonElement value) || value.ValueKind != JsonValueKind.String)
        {
            throw new InvalidDataException($"hyperparameters.{key} is missing or not a string.");
        }
        return value.GetString()!;
    }

    private static int[] RequiredIntArray(JsonElement element, string key)
    {
        if (!element.TryGetProperty(key, out JsonElement value) || value.ValueKind != JsonValueKind.Array)
        {
            throw new InvalidDataException($"hyperparameters.{key} is missing or not an array.");
        }
        var values = new List<int>();
        foreach (JsonElement item in value.EnumerateArray())
        {
            if (item.ValueKind != JsonValueKind.Number || !item.TryGetInt32(out int number) || number <= 0)
            {
                throw new InvalidDataException($"hyperparameters.{key} holds a value that is not a positive integer.");
            }
            values.Add(number);
        }
        return [.. values];
    }

    private static void RejectUnlessEqual(JsonElement element, string key, string expected, string scope = "")
    {
        if (!element.TryGetProperty(key, out JsonElement value))
        {
            return;
        }
        if (value.ValueKind != JsonValueKind.String || value.GetString() != expected)
        {
            throw new NotSupportedException(
                $"hyperparameters.{scope}{key} = {value.GetRawText()} is not supported (pack v1 hard-codes \"{expected}\").");
        }
    }

    private static void RejectNonEmpty(JsonElement element, string key)
    {
        if (element.TryGetProperty(key, out JsonElement value)
            && value.ValueKind != JsonValueKind.Null
            && !(value.ValueKind == JsonValueKind.Array && value.GetArrayLength() == 0))
        {
            throw new NotSupportedException($"hyperparameters.{key} = {value.GetRawText()} is not supported (must be empty).");
        }
    }

    private static readonly HashSet<string> SupportedKerasLayers =
        new(["InputLayer", "Embedding", "Flatten", "Concatenate", "Dense", "Dropout"], StringComparer.Ordinal);

    private static void ValidateNetworkJson(JsonElement networkJson, IReadOnlyList<int> hiddenSizes)
    {
        using JsonDocument? parsed = networkJson.ValueKind == JsonValueKind.String ? JsonDocument.Parse(networkJson.GetString()!) : null;
        JsonElement model = parsed?.RootElement ?? networkJson;
        if (model.ValueKind != JsonValueKind.Object
            || !model.TryGetProperty("config", out JsonElement config) || config.ValueKind != JsonValueKind.Object
            || !config.TryGetProperty("layers", out JsonElement layers) || layers.ValueKind != JsonValueKind.Array)
        {
            throw new InvalidDataException("network_json has no config.layers array.");
        }

        var dense = new List<(int Units, string Activation)>();
        foreach (JsonElement layer in layers.EnumerateArray())
        {
            string className = layer.TryGetProperty("class_name", out JsonElement c) && c.ValueKind == JsonValueKind.String
                ? c.GetString()!
                : throw new InvalidDataException("network_json layer without class_name.");
            if (!SupportedKerasLayers.Contains(className))
            {
                throw new NotSupportedException($"network_json layer class '{className}' is not representable in pack v1.");
            }
            if (className == "Dense")
            {
                dense.Add(ReadDenseLayer(layer));
            }
        }
        CheckDenseLayers(dense, hiddenSizes);
    }

    private static (int Units, string Activation) ReadDenseLayer(JsonElement layer)
    {
        if (!layer.TryGetProperty("config", out JsonElement config)
            || !config.TryGetProperty("units", out JsonElement units) || !units.TryGetInt32(out int unitCount)
            || !config.TryGetProperty("activation", out JsonElement activation) || activation.ValueKind != JsonValueKind.String)
        {
            throw new InvalidDataException("network_json Dense layer without units/activation.");
        }
        if (config.TryGetProperty("use_bias", out JsonElement useBias) && useBias.ValueKind == JsonValueKind.False)
        {
            throw new NotSupportedException("network_json Dense layer with use_bias=false (use_bias) is not representable in pack v1.");
        }
        return (unitCount, activation.GetString()!);
    }

    private static void CheckDenseLayers(List<(int Units, string Activation)> dense, IReadOnlyList<int> hiddenSizes)
    {
        if (dense.Count != hiddenSizes.Count + 1)
        {
            throw new NotSupportedException(
                $"network_json has {dense.Count} Dense layers but hyperparameters.layer_sizes implies {hiddenSizes.Count + 1} (units mismatch).");
        }
        for (int i = 0; i < dense.Count; i++)
        {
            bool output = i == hiddenSizes.Count;
            int expectedUnits = output ? 1 : hiddenSizes[i];
            string expectedActivation = output ? "sigmoid" : "tanh";
            if (dense[i].Units != expectedUnits)
            {
                throw new NotSupportedException(
                    $"network_json Dense layer {i} has units={dense[i].Units}, hyperparameters imply {expectedUnits} (units mismatch).");
            }
            if (dense[i].Activation != expectedActivation)
            {
                throw new NotSupportedException(
                    $"network_json Dense layer {i} has activation \"{dense[i].Activation}\"; pack v1 hard-codes \"{expectedActivation}\" (activation).");
            }
        }
    }

    #endregion
}
