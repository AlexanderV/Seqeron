using System.Buffers.Binary;
using System.Runtime.InteropServices;
using System.Security.Cryptography;

namespace Seqeron.Genomics.Oncology;

// Model-directory reader / converter, MHCF v1 pack writer / validator, info.txt and archive checksum helpers.
// Research-grade, alpha, not for clinical or diagnostic use.
public static partial class MhcflurryWeightPack
{
    #region Model directory

    /// <summary>The manifest rows of a model directory with their validated architectures.</summary>
    internal sealed class DirectoryPlan
    {
        private readonly string _directory;
        private readonly List<(ManifestEntry Entry, NetworkArchitecture Architecture)> _models;

        private DirectoryPlan(string directory, List<(ManifestEntry, NetworkArchitecture)> models)
        {
            _directory = directory;
            _models = models;
        }

        internal int Count => _models.Count;

        internal IReadOnlyList<string> ModelNames => [.. _models.Select(m => m.Entry.ModelName)];

        internal string ModelDirectory => _directory;

        internal IReadOnlyDictionary<string, string> Provenance => ReadInfoFile(_directory);

        /// <summary>Opens a directory: manifest, release-2.3.0 markers, pan-class1 rows, architectures.</summary>
        internal static DirectoryPlan Open(string modelDirectory)
        {
            ArgumentException.ThrowIfNullOrEmpty(modelDirectory);
            if (!System.IO.Directory.Exists(modelDirectory))
            {
                throw new DirectoryNotFoundException($"Model directory '{modelDirectory}' does not exist.");
            }
            string manifestPath = Path.Combine(modelDirectory, "manifest.csv");
            if (!File.Exists(manifestPath))
            {
                throw new FileNotFoundException("manifest.csv is missing from the model directory.", manifestPath);
            }
            IReadOnlyList<ManifestEntry> entries;
            using (var reader = new StreamReader(manifestPath))
            {
                entries = ReadManifest(reader);
            }
            DetectRelease230(modelDirectory);

            var models = new List<(ManifestEntry, NetworkArchitecture)>(entries.Count);
            foreach (ManifestEntry entry in entries)
            {
                if (!string.Equals(entry.Allele, PanAlleleName, StringComparison.Ordinal))
                {
                    throw new NotSupportedException(
                        $"Model '{entry.ModelName}' has allele '{entry.Allele}': only '{PanAlleleName}' pan-allele models are supported (allele-specific releases are a different model family).");
                }
                if (entry.ModelName.IndexOfAny(['/', '\\']) >= 0 || entry.ModelName.Contains("..", StringComparison.Ordinal))
                {
                    throw new InvalidDataException($"Model name '{entry.ModelName}' is not a plain file-name component.");
                }
                models.Add((entry, ParseArchitecture(entry.ConfigJson)));
            }
            return new DirectoryPlan(modelDirectory, models);
        }

        /// <summary>Reads the weights of every model, one network at a time, in manifest order.</summary>
        internal IEnumerable<PackNetwork> EnumerateNetworks()
        {
            foreach ((ManifestEntry entry, NetworkArchitecture architecture) in _models)
            {
                string path = Path.Combine(_directory, $"weights_{entry.ModelName}.npz");
                if (!File.Exists(path))
                {
                    throw new InvalidDataException($"Model '{entry.ModelName}': weights file '{Path.GetFileName(path)}' is missing.");
                }
                IReadOnlyList<NpyArray> arrays;
                using (FileStream stream = File.OpenRead(path))
                {
                    arrays = ReadNpz(stream);
                }
                yield return BuildNetwork(entry.ModelName, architecture, arrays);
            }
        }
    }

    internal static DirectoryPlan OpenDirectory(string modelDirectory) => DirectoryPlan.Open(modelDirectory);

    /// <summary>Detects the 2.3.0 release by its file markers (S5) and refuses it as "pack v2".</summary>
    private static void DetectRelease230(string modelDirectory)
    {
        string json = Path.Combine(modelDirectory, "percent_ranks.json");
        string csv = Path.Combine(modelDirectory, "percent_ranks.csv");
        if (File.Exists(json) && !File.Exists(csv))
        {
            throw new NotSupportedException($"percent_ranks.json found instead of percent_ranks.csv. {PackV2Hint}");
        }
        string sequences = Path.Combine(modelDirectory, "allele_sequences.csv");
        if (!File.Exists(sequences))
        {
            return;
        }
        using var reader = new StreamReader(sequences);
        var records = new CsvRecordReader(reader);
        _ = records.ReadNonBlankRecord();
        string[]? first = records.ReadNonBlankRecord();
        if (first is { Length: >= 2 } && first[1].Trim().Length == 39)
        {
            throw new NotSupportedException($"allele_sequences.csv holds 39-residue pseudosequences. {PackV2Hint}");
        }
    }

    private static PackNetwork BuildNetwork(string modelName, NetworkArchitecture architecture, IReadOnlyList<NpyArray> arrays)
    {
        if (arrays.Count > 1 && IsRelease230Shape(arrays))
        {
            throw new NotSupportedException($"Model '{modelName}' has 2.3.0-style tensors. {PackV2Hint}");
        }
        if (arrays[0].Shape.Length != 2 || arrays[0].Shape[0] != 0 || arrays[0].Shape[1] != EmbeddingWidth)
        {
            throw new InvalidDataException(
                $"Model '{modelName}': array_0 must be the cleared ({0},{EmbeddingWidth}) allele embedding, found ({string.Join(",", arrays[0].Shape)}).");
        }
        int denseArrays = arrays.Count - 1;
        if (denseArrays % 2 != 0)
        {
            throw new InvalidDataException($"Model '{modelName}': {denseArrays} arrays follow array_0; a kernel lacks its bias.");
        }
        int layerCount = denseArrays / 2;
        if (layerCount != architecture.HiddenLayerSizes.Count + 1)
        {
            throw new InvalidDataException(
                $"Model '{modelName}': {layerCount} dense layers stored, hyperparameters.layer_sizes implies {architecture.HiddenLayerSizes.Count + 1}.");
        }
        var layers = new PackLayer[layerCount];
        for (int i = 0; i < layerCount; i++)
        {
            NpyArray kernel = arrays[1 + (2 * i)];
            NpyArray bias = arrays[2 + (2 * i)];
            if (kernel.Shape.Length != 2 || bias.Shape.Length != 1 || bias.Shape[0] != kernel.Shape[1])
            {
                throw new InvalidDataException(
                    $"Model '{modelName}' layer {i}: kernel ({string.Join(",", kernel.Shape)}) and bias ({string.Join(",", bias.Shape)}) do not form a Dense layer.");
            }
            layers[i] = new PackLayer(kernel.Shape[0], kernel.Shape[1], kernel.Data, bias.Data);
        }
        var network = new PackNetwork(architecture.WithSkipConnections, layers);
        string? problem = CheckLayerShapes(network, architecture.HiddenLayerSizes);
        if (problem is not null)
        {
            throw new InvalidDataException($"Model '{modelName}': {problem}");
        }
        return network;
    }

    private static bool IsRelease230Shape(IReadOnlyList<NpyArray> arrays) =>
        (arrays[0].Shape.Length == 2 && arrays[0].Shape[1] == EmbeddingWidthRelease230)
        || (arrays[1].Shape.Length == 2 && (arrays[1].Shape[1] == InputWidthRelease230 || arrays[1].Shape[0] == InputWidthRelease230));

    /// <summary>
    /// INV-2: first input 1722; feedforward <c>in_i = out_{i-1}</c>; skip <c>in_1 = 1722 + out_0</c>,
    /// <c>in_i = out_{i-2} + out_{i-1}</c> for the further hidden layers; the output layer is <c>(out_last, 1)</c>;
    /// kernel and bias lengths agree with the dimensions. Returns <see langword="null"/> when consistent.
    /// </summary>
    private static string? CheckLayerShapes(PackNetwork network, IReadOnlyList<int>? hiddenSizes)
    {
        IReadOnlyList<PackLayer> layers = network.Layers;
        int hidden = layers.Count - 1;
        if (hidden < 1)
        {
            return "a network needs at least one hidden layer and the output layer.";
        }
        for (int i = 0; i <= hidden; i++)
        {
            PackLayer layer = layers[i];
            string? problem = CheckLayerArrays(layer, i)
                ?? CheckOutputWidth(layer, i, hidden, hiddenSizes)
                ?? CheckInputWidth(layers, i, hidden, network.WithSkipConnections);
            if (problem is not null)
            {
                return problem;
            }
        }
        return null;
    }

    private static string? CheckLayerArrays(PackLayer layer, int index)
    {
        if (layer.InDim <= 0 || layer.OutDim <= 0
            || (long)layer.InDim * layer.OutDim != layer.Kernel.Length
            || layer.Bias.Length != layer.OutDim)
        {
            return $"layer {index}: kernel/bias lengths do not match ({layer.InDim},{layer.OutDim}).";
        }
        return null;
    }

    private static string? CheckOutputWidth(PackLayer layer, int index, int hidden, IReadOnlyList<int>? hiddenSizes)
    {
        if (index == hidden)
        {
            return layer.OutDim == 1 ? null : $"the output layer is ({layer.InDim},{layer.OutDim}) but num_outputs = 1.";
        }
        if (hiddenSizes is not null && layer.OutDim != hiddenSizes[index])
        {
            return $"layer {index} has {layer.OutDim} units but hyperparameters.layer_sizes[{index}] = {hiddenSizes[index]}.";
        }
        return null;
    }

    private static string? CheckInputWidth(IReadOnlyList<PackLayer> layers, int index, int hidden, bool skip)
    {
        int expected;
        if (index == 0)
        {
            expected = MhcflurryAffinityPredictor.NetworkInputLength;
        }
        else if (index == hidden || !skip)
        {
            expected = layers[index - 1].OutDim;
        }
        else if (index == 1)
        {
            expected = MhcflurryAffinityPredictor.NetworkInputLength + layers[0].OutDim;
        }
        else
        {
            expected = layers[index - 2].OutDim + layers[index - 1].OutDim;
        }
        if (layers[index].InDim == expected)
        {
            return null;
        }
        string topology = skip ? "with-skip-connections" : "feedforward";
        return $"layer {index} consumes {layers[index].InDim} inputs but the {topology} rule requires {expected}.";
    }

    /// <summary>
    /// Reads a released model directory into validated pack records: <c>manifest.csv</c> rows in order, the cleared
    /// <c>(0,777)</c> <c>array_0</c> dropped, then <c>(kernel, bias)</c> pairs as dense layers; the shape rules of INV-2
    /// are enforced and the 2.3.0 release is refused (<see cref="NotSupportedException"/>, "pack v2").
    /// </summary>
    /// <param name="modelDirectory">The directory holding <c>manifest.csv</c> and the <c>weights_*.npz</c> files.</param>
    /// <returns>One <see cref="PackNetwork"/> per manifest row.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="modelDirectory"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="modelDirectory"/> is empty.</exception>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    /// <exception cref="FileNotFoundException"><c>manifest.csv</c> is missing.</exception>
    /// <exception cref="InvalidDataException">Missing weights file, malformed npz, or a shape-rule violation.</exception>
    /// <exception cref="NotSupportedException">An unsupported architecture, a non-pan allele, or the 2.3.0 release.</exception>
    public static IReadOnlyList<PackNetwork> ReadModelDirectory(string modelDirectory) =>
        [.. DirectoryPlan.Open(modelDirectory).EnumerateNetworks()];

    /// <summary>
    /// Converts a released model directory into an <c>MHCF</c> v1 pack written to <paramref name="destination"/>
    /// (which need not be seekable). The directory is validated completely in a first pass, so an unsupported
    /// architecture, a corrupt file or a shape-rule violation raises before any byte reaches the destination (INV-6);
    /// the second pass streams one network at a time, so the ~80 MB real release is never buffered.
    /// </summary>
    /// <param name="modelDirectory">The model directory.</param>
    /// <param name="destination">The writable destination stream.</param>
    /// <param name="appendChecksum">Append the 36-byte <c>"MHCS" ‖ SHA-256(body)</c> trailer (ASM-1).</param>
    /// <returns>Network count, byte count, body digest, model names and <c>info.txt</c> provenance.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="modelDirectory"/> is empty or the stream is not writable.</exception>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    /// <exception cref="FileNotFoundException"><c>manifest.csv</c> is missing.</exception>
    /// <exception cref="InvalidDataException">Corrupt or inconsistent files.</exception>
    /// <exception cref="NotSupportedException">An unsupported architecture or release.</exception>
    public static PackSummary ConvertModelDirectory(string modelDirectory, Stream destination, bool appendChecksum = true)
    {
        ArgumentException.ThrowIfNullOrEmpty(modelDirectory);
        ArgumentNullException.ThrowIfNull(destination);
        if (!destination.CanWrite)
        {
            throw new ArgumentException("The destination stream is not writable.", nameof(destination));
        }
        DirectoryPlan plan = DirectoryPlan.Open(modelDirectory);
        foreach (PackNetwork _ in plan.EnumerateNetworks())
        {
            // validation pass: nothing is retained, nothing is written
        }

        using var writer = new PackWriter(destination);
        writer.WriteHeader(plan.Count);
        foreach (PackNetwork network in plan.EnumerateNetworks())
        {
            writer.WriteNetwork(network);
        }
        string digest = writer.Finish(appendChecksum);
        return new PackSummary(plan.Count, writer.BytesWritten, digest, plan.ModelNames, ReadInfoFile(plan.ModelDirectory));
    }

    private static IReadOnlyDictionary<string, string> ReadInfoFile(string modelDirectory)
    {
        string path = Path.Combine(modelDirectory, "info.txt");
        if (!File.Exists(path))
        {
            return new Dictionary<string, string>();
        }
        using var reader = new StreamReader(path);
        return ReadInfo(reader);
    }

    /// <summary>
    /// Reads the tab-separated <c>info.txt</c> of a model directory (<c>trained on</c>, <c>package</c>, <c>hostname</c>,
    /// <c>user</c>); keys are space-padded in the released file and are trimmed. Lines without a tab are ignored.
    /// </summary>
    /// <param name="info">The file text.</param>
    /// <returns>The key/value pairs.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="info"/> is null.</exception>
    public static IReadOnlyDictionary<string, string> ReadInfo(TextReader info)
    {
        ArgumentNullException.ThrowIfNull(info);
        var values = new Dictionary<string, string>(StringComparer.Ordinal);
        string? line;
        while ((line = info.ReadLine()) is not null)
        {
            int tab = line.IndexOf('\t', StringComparison.Ordinal);
            if (tab > 0)
            {
                values[line[..tab].Trim()] = line[(tab + 1)..].Trim();
            }
        }
        return values;
    }

    #endregion

    #region Pack writer

    /// <summary>Little-endian <c>MHCF</c> v1 writer that counts and hashes everything it writes.</summary>
    private sealed class PackWriter(Stream destination) : IDisposable
    {
        private readonly IncrementalHash _hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        private readonly byte[] _chunk = new byte[1 << 16];

        internal long BytesWritten { get; private set; }

        internal void WriteHeader(int networkCount)
        {
            WriteBody(PackMagic);
            WriteInt32(WeightPackVersion);
            WriteInt32(networkCount);
        }

        internal void WriteNetwork(PackNetwork network)
        {
            WriteInt32(network.WithSkipConnections ? TopologyWithSkipConnections : TopologyFeedforward);
            WriteInt32(network.Layers.Count);
            foreach (PackLayer layer in network.Layers)
            {
                WriteInt32(layer.InDim);
                WriteInt32(layer.OutDim);
                WriteFloats(layer.Kernel);
                WriteFloats(layer.Bias);
            }
        }

        /// <summary>Optionally appends the trailer and returns the body digest as lower-case hex.</summary>
        internal string Finish(bool appendChecksum)
        {
            byte[] digest = _hash.GetHashAndReset();
            if (appendChecksum)
            {
                destination.Write(TrailerMagic);
                destination.Write(digest);
                BytesWritten += TrailerLength;
            }
            destination.Flush();
            return Convert.ToHexStringLower(digest);
        }

        public void Dispose() => _hash.Dispose();

        private void WriteBody(ReadOnlySpan<byte> bytes)
        {
            destination.Write(bytes);
            _hash.AppendData(bytes);
            BytesWritten += bytes.Length;
        }

        private void WriteInt32(int value)
        {
            Span<byte> buffer = stackalloc byte[4];
            BinaryPrimitives.WriteInt32LittleEndian(buffer, value);
            WriteBody(buffer);
        }

        private void WriteFloats(float[] values)
        {
            if (BitConverter.IsLittleEndian)
            {
                WriteBody(MemoryMarshal.AsBytes(values.AsSpan()));
                return;
            }
            int perChunk = _chunk.Length / sizeof(float);
            for (int offset = 0; offset < values.Length; offset += perChunk)
            {
                int count = Math.Min(perChunk, values.Length - offset);
                for (int i = 0; i < count; i++)
                {
                    BinaryPrimitives.WriteSingleLittleEndian(_chunk.AsSpan(i * sizeof(float)), values[offset + i]);
                }
                WriteBody(_chunk.AsSpan(0, count * sizeof(float)));
            }
        }
    }

    /// <summary>
    /// Writes <paramref name="networks"/> as an <c>MHCF</c> v1 pack (the layout read by
    /// <see cref="MhcflurryAffinityPredictor.LoadWeightPack(Stream)"/>): magic, int32 version 1, int32 network count, then per
    /// network int32 topology (0 feedforward, 1 with-skip-connections), int32 dense-layer count and per layer int32 inDim,
    /// int32 outDim, row-major float32 kernel, float32 bias. All records are validated first (INV-2), so an inconsistent
    /// record raises before any byte is written.
    /// </summary>
    /// <param name="destination">The writable destination.</param>
    /// <param name="networks">The networks (at least one).</param>
    /// <param name="appendChecksum">Append the 36-byte <c>"MHCS" ‖ SHA-256(body)</c> trailer (ASM-1).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No network, a non-writable stream, or an inconsistent record.</exception>
    public static void WritePack(Stream destination, IReadOnlyList<PackNetwork> networks, bool appendChecksum = true)
    {
        ArgumentNullException.ThrowIfNull(destination);
        ArgumentNullException.ThrowIfNull(networks);
        if (networks.Count == 0)
        {
            throw new ArgumentException("A pack needs at least one network.", nameof(networks));
        }
        if (!destination.CanWrite)
        {
            throw new ArgumentException("The destination stream is not writable.", nameof(destination));
        }
        for (int i = 0; i < networks.Count; i++)
        {
            string? problem = CheckLayerShapes(networks[i], hiddenSizes: null);
            if (problem is not null)
            {
                throw new ArgumentException($"Network {i}: {problem}", nameof(networks));
            }
        }
        using var writer = new PackWriter(destination);
        writer.WriteHeader(networks.Count);
        foreach (PackNetwork network in networks)
        {
            writer.WriteNetwork(network);
        }
        writer.Finish(appendChecksum);
    }

    #endregion

    #region Pack validation / loading

    /// <summary>Reads through a stream, hashing and counting what it consumes.</summary>
    private sealed class HashingReader(Stream source, IncrementalHash hash)
    {
        internal void ReadExactly(Span<byte> buffer)
        {
            source.ReadExactly(buffer);
            hash.AppendData(buffer);
        }

        internal int ReadInt32()
        {
            Span<byte> buffer = stackalloc byte[4];
            ReadExactly(buffer);
            return BinaryPrimitives.ReadInt32LittleEndian(buffer);
        }

        internal void Skip(long count)
        {
            Span<byte> buffer = stackalloc byte[4096];
            while (count > 0)
            {
                Span<byte> part = buffer[..(int)Math.Min(count, buffer.Length)];
                ReadExactly(part);
                count -= part.Length;
            }
        }
    }

    /// <summary>
    /// Validates an <c>MHCF</c> v1 pack without loading it: magic, version 1, at least one network, topology codes,
    /// layer counts and dimensions, a first input of 1722, every byte present; then the trailer. When a 36-byte
    /// <c>"MHCS" ‖ SHA-256(body)</c> trailer follows, its digest is verified (ASM-1, FIPS 180-4); any other trailing
    /// bytes make the pack invalid. Never throws on corrupt content.
    /// </summary>
    /// <param name="pack">The pack stream, read from its current position.</param>
    /// <returns>The verdict with the reason when invalid.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="pack"/> is null.</exception>
    public static PackValidation ValidatePack(Stream pack)
    {
        ArgumentNullException.ThrowIfNull(pack);
        using var hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        int networks = 0;
        try
        {
            ScanBody(new HashingReader(pack, hash), out networks);
        }
        catch (EndOfStreamException)
        {
            return new PackValidation(false, networks, false, "Unexpected end of weight pack (truncated).");
        }
        catch (InvalidDataException ex)
        {
            return new PackValidation(false, networks, false, ex.Message);
        }
        byte[] bodyDigest = hash.GetHashAndReset();
        return CheckTrailer(pack, bodyDigest, networks);
    }

    private static PackValidation CheckTrailer(Stream pack, byte[] bodyDigest, int networks)
    {
        Span<byte> tail = stackalloc byte[TrailerLength + 1];
        int filled = 0;
        int read;
        while (filled < tail.Length && (read = pack.Read(tail[filled..])) > 0)
        {
            filled += read;
        }
        if (filled == 0)
        {
            return new PackValidation(true, networks, false, null);
        }
        if (filled != TrailerLength || !tail[..TrailerMagic.Length].SequenceEqual(TrailerMagic))
        {
            return new PackValidation(false, networks, false,
                "Trailing bytes after the last network are not a 36-byte 'MHCS' checksum trailer.");
        }
        ReadOnlySpan<byte> stored = tail[TrailerMagic.Length..TrailerLength];
        if (!CryptographicOperations.FixedTimeEquals(stored, bodyDigest))
        {
            return new PackValidation(false, networks, true,
                $"Checksum mismatch: the trailer stores {Convert.ToHexStringLower(stored)}, the body hashes to {Convert.ToHexStringLower(bodyDigest)}.");
        }
        return new PackValidation(true, networks, true, null);
    }

    private static void ScanBody(HashingReader reader, out int declared)
    {
        declared = 0;
        Span<byte> magic = stackalloc byte[PackMagic.Length];
        reader.ReadExactly(magic);
        if (!magic.SequenceEqual(PackMagic))
        {
            throw new InvalidDataException("Not an MHCflurry weight pack (bad magic).");
        }
        int version = reader.ReadInt32();
        if (version != WeightPackVersion)
        {
            throw new InvalidDataException($"Unsupported MHCflurry weight-pack version {version} (expected {WeightPackVersion}).");
        }
        int count = reader.ReadInt32();
        if (count <= 0)
        {
            throw new InvalidDataException("Weight pack contains no networks.");
        }
        declared = count;
        for (int n = 0; n < count; n++)
        {
            ScanNetwork(reader);
        }
    }

    private static void ScanNetwork(HashingReader reader)
    {
        int topology = reader.ReadInt32();
        if (topology != TopologyFeedforward && topology != TopologyWithSkipConnections)
        {
            throw new InvalidDataException($"Unknown topology code {topology} in weight pack.");
        }
        int layerCount = reader.ReadInt32();
        if (layerCount < 2)
        {
            throw new InvalidDataException("A network must have at least one hidden layer plus an output layer.");
        }
        for (int layer = 0; layer < layerCount; layer++)
        {
            int inDim = reader.ReadInt32();
            int outDim = reader.ReadInt32();
            if (inDim <= 0 || outDim <= 0 || (long)inDim * outDim > int.MaxValue)
            {
                throw new InvalidDataException("Invalid dense-layer dimensions in weight pack.");
            }
            if (layer == 0 && inDim != MhcflurryAffinityPredictor.NetworkInputLength)
            {
                throw new InvalidDataException(
                    $"First dense layer input dim {inDim} != expected {MhcflurryAffinityPredictor.NetworkInputLength}.");
            }
            reader.Skip(((long)inDim * outDim + outDim) * sizeof(float));
        }
    }

    /// <summary>
    /// Loads a pack: verifies the ASM-1 trailer when present (and the structure), then delegates to the unchanged
    /// <see cref="MhcflurryAffinityPredictor.LoadWeightPack(Stream)"/>. A non-seekable stream is buffered in memory.
    /// </summary>
    /// <param name="pack">The pack stream (with or without a trailer).</param>
    /// <returns>The ensemble in pack order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="pack"/> is null.</exception>
    /// <exception cref="InvalidDataException">The pack is structurally invalid or its checksum does not match.</exception>
    public static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadWeightPack(Stream pack)
    {
        ArgumentNullException.ThrowIfNull(pack);
        Stream source = pack;
        MemoryStream? buffer = null;
        try
        {
            if (!pack.CanSeek)
            {
                buffer = new MemoryStream();
                pack.CopyTo(buffer);
                buffer.Position = 0;
                source = buffer;
            }
            long start = source.Position;
            PackValidation verdict = ValidatePack(source);
            if (!verdict.IsValid)
            {
                throw new InvalidDataException(verdict.Error);
            }
            source.Position = start;
            return MhcflurryAffinityPredictor.LoadWeightPack(source);
        }
        finally
        {
            buffer?.Dispose();
        }
    }

    internal static MhcflurryAffinityPredictor.Network ToNetwork(PackNetwork network)
    {
        var layers = new MhcflurryAffinityPredictor.DenseLayer[network.Layers.Count];
        for (int i = 0; i < layers.Length; i++)
        {
            PackLayer layer = network.Layers[i];
            layers[i] = new MhcflurryAffinityPredictor.DenseLayer(layer.Kernel, layer.Bias, layer.InDim, layer.OutDim);
        }
        return new MhcflurryAffinityPredictor.Network(layers, network.WithSkipConnections);
    }

    #endregion

    #region Archive checksum

    /// <summary>
    /// Compares the SHA-256 of a downloaded archive with a published digest (hex, case-insensitive), streaming the file
    /// through <see cref="ChecksumVerifier"/> (FIPS 180-4).
    /// </summary>
    /// <param name="path">The archive path.</param>
    /// <param name="expectedSha256Hex">The published digest.</param>
    /// <returns><see langword="true"/> when the digests are equal; a mismatch returns <see langword="false"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static bool VerifyArchiveSha256(string path, string expectedSha256Hex)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(expectedSha256Hex);
        string actual = ChecksumVerifier.ComputeFileHex(path, ChecksumAlgorithm.Sha256);
        return string.Equals(actual, expectedSha256Hex.Trim(), StringComparison.OrdinalIgnoreCase);
    }

    #endregion
}
