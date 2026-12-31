using System.Globalization;
using System.IO.Compression;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Analysis;

// MoRFchibi 2.0 (MC2): Malhis N, Gsponer J et al., NawarMalhis/MC2 (lib.py, models.py, Bayes.py, param.py). An ensemble of four
// 3-convolution / 2-dense CNNs (class C3F2) scoring molecular recognition features, followed by a prior correction of each
// model's posterior and a five-point smoothing. The repository carries no licence, so the trained weights (Models/MM0-3.cnn)
// and the parameter tables (Stuff/*.tsv) are supplied by the caller (git clone of the repository) and not bundled.
public static partial class DisorderPredictor
{
    /// <summary>
    /// The MoRFchibi 2.0 parameter set: four PyTorch state dictionaries (<c>MM0.cnn</c>..<c>MM3.cnn</c>), the pairwise-potential
    /// matrix (<c>Stuff/P.tsv</c>), the residue count features (<c>Stuff/LNPPI.tsv</c>) and the four priors (<c>Stuff/priors.tsv</c>).
    /// </summary>
    public sealed class MoRFchibiParameters
    {
        internal const int Channels = 7;
        internal const int InputLength = 510;
        internal const int Window = 10;
        internal const int Padding = 250;

        private static readonly string[] CountTracks = { "PDB", "IDR", "Linker", "P_bind", "N_bind" };

        internal sealed class Cnn
        {
            internal float[] Conv1W = null!, Conv1B = null!, Conv2W = null!, Conv2B = null!, Conv3W = null!, Conv3B = null!;
            internal float[] Fc1W = null!, Fc1B = null!, Fc2W = null!, Fc2B = null!;
        }

        internal readonly Cnn[] Models;
        internal readonly float[] Priors;
        internal readonly Dictionary<char, int> PotentialIndex;
        internal readonly double[][] Potential;                       // [residue index] -> 20 values
        internal readonly Dictionary<string, Dictionary<char, double>> Counts;

        private MoRFchibiParameters(
            Cnn[] models, float[] priors, Dictionary<char, int> index, double[][] potential,
            Dictionary<string, Dictionary<char, double>> counts)
        {
            Models = models;
            Priors = priors;
            PotentialIndex = index;
            Potential = potential;
            Counts = counts;
        }

        /// <summary>Loads <c>Models/MM0..3.cnn</c> and <c>Stuff/{P,LNPPI,priors}.tsv</c> from a clone of the MC2 repository.</summary>
        /// <exception cref="ArgumentException"><paramref name="directory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A file is missing.</exception>
        /// <exception cref="FormatException">A file is malformed.</exception>
        public static MoRFchibiParameters LoadFromDirectory(string directory)
        {
            ArgumentException.ThrowIfNullOrEmpty(directory);
            var streams = new List<Stream>();
            try
            {
                for (int k = 0; k < 4; k++)
                    streams.Add(File.OpenRead(Path.Combine(directory, "Models", $"MM{k}.cnn")));
                using var p = new StreamReader(Path.Combine(directory, "Stuff", "P.tsv"));
                using var c = new StreamReader(Path.Combine(directory, "Stuff", "LNPPI.tsv"));
                using var pr = new StreamReader(Path.Combine(directory, "Stuff", "priors.tsv"));
                return Load(streams, p, c, pr);
            }
            finally
            {
                foreach (var s in streams) s.Dispose();
            }
        }

        /// <summary>Loads the parameter set from streams/readers.</summary>
        /// <param name="models">The four <c>.cnn</c> files (PyTorch zip checkpoints of <c>C3F2</c>), in model order.</param>
        /// <param name="potentialMatrix"><c>P.tsv</c>: header '.' + 20 residues, then one row per residue.</param>
        /// <param name="counts"><c>LNPPI.tsv</c>: lines '&lt;track&gt; &lt;residue&gt; &lt;value&gt;' (the program halves the values).</param>
        /// <param name="priors"><c>priors.tsv</c>: '&lt;model index&gt; &lt;prior&gt;' lines.</param>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="FormatException">A file is malformed or a model has unexpected tensors.</exception>
        public static MoRFchibiParameters Load(
            IReadOnlyList<Stream> models, TextReader potentialMatrix, TextReader counts, TextReader priors)
        {
            ArgumentNullException.ThrowIfNull(models);
            ArgumentNullException.ThrowIfNull(potentialMatrix);
            ArgumentNullException.ThrowIfNull(counts);
            ArgumentNullException.ThrowIfNull(priors);
            if (models.Count != 4)
                throw new FormatException("MoRFchibi 2.0 needs exactly four models (MM0..MM3).");

            var cnns = models.Select(ReadCnn).ToArray();

            var priorList = new List<float>();
            for (string? line = priors.ReadLine(); line != null; line = priors.ReadLine())
            {
                if (line.Length < 3) continue; // lib.load_models: len(line) < 3 is skipped
                var f = line.Trim().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (f.Length < 2) throw new FormatException("priors.tsv line needs '<index> <prior>'.");
                priorList.Add((float)double.Parse(f[1], NumberStyles.Float, CultureInfo.InvariantCulture));
            }
            if (priorList.Count != 4)
                throw new FormatException($"priors.tsv must hold 4 priors, found {priorList.Count}.");

            var index = new Dictionary<char, int>();
            var rows = new Dictionary<char, double[]>();
            var order = new List<char>();
            for (string? line = potentialMatrix.ReadLine(); line != null; line = potentialMatrix.ReadLine())
            {
                var f = line.Trim().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (f.Length <= 1) continue;
                if (f[0] == ".")
                {
                    for (int i = 1; i < f.Length; i++) { index[f[i][0]] = i - 1; order.Add(f[i][0]); }
                }
                else
                {
                    rows[f[0][0]] = f.Skip(1).Select(s => double.Parse(s, NumberStyles.Float, CultureInfo.InvariantCulture)).ToArray();
                }
            }
            if (order.Count != 20 || order.Any(a => !rows.ContainsKey(a) || rows[a].Length != 20))
                throw new FormatException("P.tsv must be a '.'-headed 20x20 matrix.");
            var potential = new double[20][];
            foreach (var a in order) potential[index[a]] = rows[a];

            var countTable = new Dictionary<string, Dictionary<char, double>>();
            for (string? line = counts.ReadLine(); line != null; line = counts.ReadLine())
            {
                var f = line.Trim().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (f.Length == 0) continue;
                if (f.Length < 3) throw new FormatException("LNPPI.tsv line needs '<track> <residue> <value>'.");
                if (!countTable.TryGetValue(f[0], out var track)) countTable[f[0]] = track = new Dictionary<char, double>();
                track[f[1][0]] = double.Parse(f[2], NumberStyles.Float, CultureInfo.InvariantCulture) / 2.0;
            }
            foreach (var t in CountTracks)
                if (!countTable.ContainsKey(t)) throw new FormatException($"LNPPI.tsv has no '{t}' track.");

            return new MoRFchibiParameters(cnns, priorList.ToArray(), index, potential, countTable);
        }

        private static Cnn ReadCnn(Stream stream)
        {
            ArgumentNullException.ThrowIfNull(stream);
            var tensors = TorchCheckpoint.Read(stream);
            float[] Get(string name, params int[] shape)
            {
                if (!tensors.TryGetValue(name, out var t))
                    throw new FormatException($"MoRFchibi model lacks tensor '{name}'.");
                if (!t.Shape.SequenceEqual(shape))
                    throw new FormatException($"Tensor '{name}' has shape [{string.Join(",", t.Shape)}], expected [{string.Join(",", shape)}].");
                return t.Data;
            }
            return new Cnn
            {
                Conv1W = Get("conv1.weight", 13, 7, 7), Conv1B = Get("conv1.bias", 13),
                Conv2W = Get("conv2.weight", 19, 13, 7), Conv2B = Get("conv2.bias", 19),
                Conv3W = Get("conv3.weight", 25, 19, 7), Conv3B = Get("conv3.bias", 25),
                Fc1W = Get("fc1.weight", 150, 12000), Fc1B = Get("fc1.bias", 150),
                Fc2W = Get("fc2.weight", 10, 150), Fc2B = Get("fc2.bias", 10)
            };
        }
    }

    /// <summary>
    /// MoRFchibi 2.0 per-residue MoRF propensity (MC2 <c>lib.score_ensemble</c>): seven input tracks (pairwise-potential sums over
    /// ±10 residues and over the 11-35 ring, plus the PDB/IDR/Linker/P_bind/N_bind residue propensities) are cut into windows of ten
    /// residues with 250 residues of zero-padded context on either side; each of the four CNNs gives a sigmoid posterior per residue,
    /// corrected for its training prior by <c>bayes_evidence</c> (posterior·(1−prior) / (posterior + prior − 2·posterior·prior)),
    /// the four are averaged and smoothed with a five-point window with replicated edges. Arithmetic is single precision as in the
    /// PyTorch/NumPy reference.
    /// </summary>
    /// <remarks>
    /// The sequence is upper-cased (the reference raises on lowercase); the first residue must be one of the 20 standard amino acids
    /// (the reference raises <c>KeyError</c>), other non-standard characters get 0 for the two potential tracks and 50.0 for the
    /// count tracks, exactly as <c>lib.gen_features_counts/get_features_p</c> do.
    /// </remarks>
    /// <param name="sequence">Protein sequence.</param>
    /// <param name="parameters">Caller-supplied MC2 parameters.</param>
    /// <returns>Per-residue score (higher = more likely a MoRF).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentException">The sequence is empty or starts with a non-standard residue.</exception>
    public static double[] PredictMoRFchibi(string sequence, MoRFchibiParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        string seq = SequenceCase.ToUpperAscii(sequence);
        if (!parameters.PotentialIndex.ContainsKey(seq[0]))
            throw new ArgumentException("The first residue must be one of the 20 standard amino acids.", nameof(sequence));

        int length = seq.Length;
        var tracks = MoRFchibiFeatures(seq, parameters);

        const int w = MoRFchibiParameters.Window, pad = MoRFchibiParameters.Padding, inLen = MoRFchibiParameters.InputLength;
        int windows = (length + w - 1) / w;
        int total = windows * w;
        // tmp[track] = pad zeros + feature + (pad + total − length) zeros
        var padded = new float[MoRFchibiParameters.Channels][];
        for (int c = 0; c < padded.Length; c++)
        {
            padded[c] = new float[pad + length + pad + total - length];
            for (int i = 0; i < length; i++) padded[c][pad + i] = (float)tracks[c][i];
        }

        var mean = new float[total];
        var input = new float[MoRFchibiParameters.Channels * inLen];
        var logits = new float[total];
        for (int m = 0; m < parameters.Models.Length; m++)
        {
            for (int win = 0; win < windows; win++)
            {
                for (int c = 0; c < padded.Length; c++)
                    Array.Copy(padded[c], win * w, input, c * inLen, inLen);
                MoRFchibiForward(parameters.Models[m], input, logits.AsSpan(win * w, w));
            }
            float prior = parameters.Priors[m];
            for (int i = 0; i < total; i++)
            {
                float posterior = 1f / (1f + MathF.Exp(-logits[i]));
                float numerator = posterior * (1 - prior);
                float denominator = posterior + prior - 2 * posterior * prior;
                float corrected = numerator / denominator;
                if (m == 0) mean[i] = corrected; else mean[i] += corrected;
            }
        }
        for (int i = 0; i < total; i++) mean[i] /= 4f;

        var result = new double[length];
        for (int i = 0; i < length; i++)
        {
            float s0 = mean[Math.Max(i - 2, 0)], s1 = mean[Math.Max(i - 1, 0)], s2 = mean[i];
            float s3 = mean[Math.Min(i + 1, total - 1)], s4 = mean[Math.Min(i + 2, total - 1)];
            result[i] = (s0 + s1 + s2 + s3 + s4) / 5f;
        }
        return result;
    }

    private static double[][] MoRFchibiFeatures(string seq, MoRFchibiParameters p)
    {
        int n = seq.Length;
        var w1 = new double[n];
        var w2 = new double[n];
        const int near = 10, far = 25;
        var index = p.PotentialIndex;

        // The reference keeps running residue counts: w1 window = [i-10, i+10] \ {i}; w2 ring = [i-34, i-11] ∪ [i+11, i+35]
        // (lib.get_features_p drops the left element seq[i-35] one step early, so the left arm is 24 wide, the right arm 25; kept as is
        // because the trained weights expect this feature). Out-of-range and non-standard positions are not counted.
        var counts1 = new int[20];
        var counts2 = new int[20];
        void Add(int[] counts, int pos, int delta)
        {
            if (pos >= 0 && pos < n && index.TryGetValue(seq[pos], out int k)) counts[k] += delta;
        }
        for (int j = 1; j <= near; j++) Add(counts1, j, 1);
        for (int j = near + 1; j <= near + far; j++) Add(counts2, j, 1);

        for (int i = 0; i < n; i++)
        {
            if (i > 0)
            {
                Add(counts1, i - near - 1, -1);
                Add(counts1, i, -1);
                Add(counts1, i - 1, 1);
                Add(counts1, i + near, 1);

                Add(counts2, i - near - far, -1);
                Add(counts2, i + near, -1);
                Add(counts2, i - near - 1, 1);
                Add(counts2, i + near + far, 1);
            }
            if (index.TryGetValue(seq[i], out int self))
            {
                var row = p.Potential[self];
                double a = 0, b = 0;
                for (int k = 0; k < 20; k++)
                {
                    a += counts1[k] * row[k];
                    b += counts2[k] * row[k];
                }
                w1[i] = a;
                w2[i] = b;
            }
        }

        double[] Track(string name)
        {
            var table = p.Counts[name];
            var t = new double[n];
            for (int i = 0; i < n; i++) t[i] = table.TryGetValue(seq[i], out double v) ? v : 50.0;
            return t;
        }
        return new[] { w1, w2, Track("PDB"), Track("IDR"), Track("Linker"), Track("P_bind"), Track("N_bind") };
    }

    private static void MoRFchibiForward(MoRFchibiParameters.Cnn net, float[] input, Span<float> output)
    {
        const int k = 7;
        var a1 = Conv1d(input, 7, 510, net.Conv1W, net.Conv1B, 13, k, relu: true);   // 13 x 504
        var p1 = AvgPool1d(a1, 13, 504, k);                                            // 13 x 498
        var a2 = Conv1d(p1, 13, 498, net.Conv2W, net.Conv2B, 19, k, relu: true);     // 19 x 492
        var p2 = AvgPool1d(a2, 19, 492, k);                                            // 19 x 486
        var a3 = Conv1d(p2, 19, 486, net.Conv3W, net.Conv3B, 25, k, relu: true);     // 25 x 480 = 12000

        var hidden = new float[150];
        for (int o = 0; o < 150; o++)
        {
            float sum = 0;
            int row = o * 12000;
            for (int i = 0; i < 12000; i++) sum += net.Fc1W[row + i] * a3[i];
            sum += net.Fc1B[o];
            hidden[o] = sum > 0 ? sum : 0;
        }
        for (int o = 0; o < 10; o++)
        {
            float sum = 0;
            for (int i = 0; i < 150; i++) sum += net.Fc2W[o * 150 + i] * hidden[i];
            output[o] = sum + net.Fc2B[o];
        }
    }

    private static float[] Conv1d(float[] x, int inChannels, int inLength, float[] weight, float[] bias, int outChannels, int kernel, bool relu)
    {
        int outLength = inLength - kernel + 1;
        var y = new float[outChannels * outLength];
        for (int o = 0; o < outChannels; o++)
        {
            for (int t = 0; t < outLength; t++)
            {
                float sum = 0;
                for (int c = 0; c < inChannels; c++)
                {
                    int wBase = (o * inChannels + c) * kernel;
                    int xBase = c * inLength + t;
                    for (int j = 0; j < kernel; j++) sum += weight[wBase + j] * x[xBase + j];
                }
                sum += bias[o];
                y[o * outLength + t] = relu && sum < 0 ? 0 : sum;
            }
        }
        return y;
    }

    private static float[] AvgPool1d(float[] x, int channels, int inLength, int kernel)
    {
        int outLength = inLength - kernel + 1;
        var y = new float[channels * outLength];
        for (int c = 0; c < channels; c++)
            for (int t = 0; t < outLength; t++)
            {
                float sum = 0;
                for (int j = 0; j < kernel; j++) sum += x[c * inLength + t + j];
                y[c * outLength + t] = sum / kernel;
            }
        return y;
    }

    /// <summary>Minimal reader of the tensors of a PyTorch zip checkpoint (state dict of float32 tensors, pickle protocol 2).</summary>
    internal static class TorchCheckpoint
    {
        internal sealed record Tensor(int[] Shape, float[] Data);

        private sealed record Global(string Module, string Name);
        private sealed record StorageRef(string Key, bool IsInteger = false);
        private sealed record TensorRef(StorageRef Storage, long Offset, int[] Shape, int[] Stride);
        private static readonly object MarkToken = new();

        internal static Dictionary<string, Tensor> Read(Stream stream)
        {
            try
            {
                return ReadCore(stream);
            }
            catch (Exception e) when (e is InvalidDataException or IndexOutOfRangeException or KeyNotFoundException or InvalidCastException or ArgumentException)
            {
                throw new FormatException("Not a readable PyTorch state-dict checkpoint: " + e.Message, e);
            }
        }

        private static Dictionary<string, Tensor> ReadCore(Stream stream)
        {
            if (!stream.CanSeek) throw new ArgumentException("The checkpoint stream must be seekable.", nameof(stream));
            long origin = stream.Position;
            int m0 = stream.ReadByte(), m1 = stream.ReadByte();
            stream.Position = origin;
            return m0 == 'P' && m1 == 'K' ? ReadZip(stream) : ReadLegacy(stream);
        }

        // Zip container (torch >= 1.6): data.pkl + data/<key> storages. A pytorch-lightning checkpoint nests the weights under
        // 'state_dict' (the remaining entries -- optimizer state, loop counters, hyper-parameters -- are parsed and ignored).
        private static Dictionary<string, Tensor> ReadZip(Stream stream)
        {
            using var zip = new ZipArchive(stream, ZipArchiveMode.Read, leaveOpen: true);
            var pickleEntry = zip.Entries.FirstOrDefault(e => e.FullName.EndsWith("/data.pkl", StringComparison.Ordinal) || e.FullName == "data.pkl")
                ?? throw new FormatException("Not a PyTorch zip checkpoint: data.pkl not found.");
            string root = pickleEntry.FullName[..^"data.pkl".Length];

            byte[] pickle;
            using (var s = pickleEntry.Open())
            using (var ms = new MemoryStream())
            {
                s.CopyTo(ms);
                pickle = ms.ToArray();
            }

            var refs = StateDictRefs(Unpickle(pickle, 0, out _));
            var storages = new Dictionary<string, float[]>();
            return BuildTensors(refs, key =>
            {
                if (storages.TryGetValue(key, out var cached)) return cached;
                var entry = zip.GetEntry(root + "data/" + key)
                    ?? throw new FormatException($"Storage '{key}' missing in checkpoint.");
                using var s = entry.Open();
                using var ms = new MemoryStream();
                s.CopyTo(ms);
                return storages[key] = ToFloats(ms.ToArray(), 0, (int)ms.Length);
            });
        }

        // Legacy container (torch < 1.6, torch.save(..., _use_new_zipfile_serialization=False)): magic, protocol and system-info
        // pickles, the state-dict pickle, the pickled list of storage keys, then per key an int64 element count and the raw floats.
        private static Dictionary<string, Tensor> ReadLegacy(Stream stream)
        {
            using var ms = new MemoryStream();
            stream.CopyTo(ms);
            byte[] data = ms.ToArray();
            int p = 0;
            object magic = Unpickle(data, p, out p);
            if (magic is not BigInteger m || m != BigInteger.Parse("119547037146038801333356", CultureInfo.InvariantCulture))
                throw new FormatException("Not a PyTorch checkpoint: bad magic number.");
            Unpickle(data, p, out p);                                                            // protocol version
            Unpickle(data, p, out p);                                                            // system info
            var refs = StateDictRefs(Unpickle(data, p, out p));
            if (Unpickle(data, p, out p) is not List<object> keys) throw new FormatException("Storage key list missing.");
            var storages = new Dictionary<string, float[]>();
            foreach (var k in keys)
            {
                long count = BitConverter.ToInt64(data, p);
                p += 8;
                if (count < 0 || p + count * 4 > data.Length) throw new FormatException("Storage exceeds the file.");
                storages[(string)k] = ToFloats(data, p, checked((int)count * 4));
                p += (int)count * 4;
            }
            return BuildTensors(refs, key => storages.TryGetValue(key, out var s) ? s : throw new FormatException($"Storage '{key}' missing in checkpoint."));
        }

        private static float[] ToFloats(byte[] bytes, int offset, int length)
        {
            if (length % 4 != 0) throw new FormatException("Storage size is not a multiple of 4.");
            var storage = new float[length / 4];
            Buffer.BlockCopy(bytes, offset, storage, 0, length);
            return storage;
        }

        private static Dictionary<string, TensorRef> StateDictRefs(object top)
        {
            if (top is not List<KeyValuePair<object, object>> items)
                throw new FormatException("Checkpoint root is not a state dictionary.");
            var nested = items.FirstOrDefault(kv => kv.Key is "state_dict" && kv.Value is List<KeyValuePair<object, object>>);
            if (nested.Value is List<KeyValuePair<object, object>> inner) items = inner;
            var refs = new Dictionary<string, TensorRef>();
            foreach (var (key, value) in items)
                if (key is string name && value is TensorRef tensor)
                    refs[name] = tensor;
            return refs;
        }

        private static Dictionary<string, Tensor> BuildTensors(Dictionary<string, TensorRef> refs, Func<string, float[]> storageOf)
        {
            var result = new Dictionary<string, Tensor>();
            foreach (var (name, r) in refs)
            {
                if (r.Storage.IsInteger)
                    continue;
                var storage = storageOf(r.Storage.Key);
                long count = r.Shape.Aggregate(1L, (a, b) => a * b);
                // row-major result; a non-contiguous (e.g. transposed, strides (1, rows)) tensor is gathered through its strides
                bool contiguous = true;
                long expected = 1;
                for (int d = r.Shape.Length - 1; d >= 0; d--)
                {
                    if (r.Shape[d] != 1 && r.Stride[d] != expected)
                        contiguous = false;
                    expected *= r.Shape[d];
                }
                long last = r.Offset;
                for (int d = 0; d < r.Shape.Length; d++)
                    last += (long)(r.Shape[d] - 1) * r.Stride[d];
                if (count > 0 && (r.Offset < 0 || last >= storage.Length || r.Offset + (contiguous ? count : 1) > storage.Length))
                    throw new FormatException($"Tensor '{name}' exceeds its storage.");
                var data = new float[count];
                if (contiguous)
                {
                    Array.Copy(storage, r.Offset, data, 0, count);
                }
                else
                {
                    var index = new int[r.Shape.Length];
                    for (long i = 0; i < count; i++)
                    {
                        long source = r.Offset;
                        for (int d = 0; d < index.Length; d++)
                            source += (long)index[d] * r.Stride[d];
                        data[i] = storage[source];
                        for (int d = index.Length - 1; d >= 0 && ++index[d] == r.Shape[d]; d--)
                            index[d] = 0;
                    }
                }
                result[name] = new Tensor(r.Shape, data);
            }
            return result;
        }

        // Returns the final stack item. dicts are represented as List<KeyValuePair<object,object>> (insertion order).
        private static object Unpickle(byte[] data, int start, out int end)
        {
            var stack = new List<object>();
            var memo = new Dictionary<int, object>();
            int p = start;

            int ReadInt(int n)
            {
                int v = 0;
                for (int i = 0; i < n; i++) v |= data[p + i] << (8 * i);
                p += n;
                return v;
            }
            object Pop() { var o = stack[^1]; stack.RemoveAt(stack.Count - 1); return o; }
            List<object> PopToMark()
            {
                int m = stack.FindLastIndex(o => ReferenceEquals(o, MarkToken));
                if (m < 0) throw new FormatException("Pickle MARK missing.");
                var items = stack.GetRange(m + 1, stack.Count - m - 1);
                stack.RemoveRange(m, stack.Count - m);
                return items;
            }
            while (true)
            {
                byte op = data[p++];
                switch ((char)op)
                {
                    case '\x80': p++; break;                                                     // PROTO
                    case 'c':                                                                    // GLOBAL
                        {
                            int nl1 = Array.IndexOf(data, (byte)'\n', p);
                            int nl2 = Array.IndexOf(data, (byte)'\n', nl1 + 1);
                            stack.Add(new Global(Encoding.ASCII.GetString(data, p, nl1 - p), Encoding.ASCII.GetString(data, nl1 + 1, nl2 - nl1 - 1)));
                            p = nl2 + 1;
                            break;
                        }
                    case ')': stack.Add(Array.Empty<object>()); break;                           // EMPTY_TUPLE
                    case '}': stack.Add(new List<KeyValuePair<object, object>>()); break;        // EMPTY_DICT
                    case ']': stack.Add(new List<object>()); break;                              // EMPTY_LIST
                    case '(': stack.Add(MarkToken); break;                                      // MARK
                    case 'q': memo[data[p++]] = stack[^1]; break;                                // BINPUT
                    case 'r': { int i = ReadInt(4); memo[i] = stack[^1]; break; }                // LONG_BINPUT
                    case 'h': stack.Add(memo[data[p++]]); break;                                 // BINGET
                    case 'j': stack.Add(memo[ReadInt(4)]); break;                                // LONG_BINGET
                    case 'K': stack.Add(data[p++]); break;                                       // BININT1
                    case 'M': stack.Add(ReadInt(2)); break;                                      // BININT2
                    case 'J': stack.Add(ReadInt(4)); break;                                      // BININT
                    case 'X':                                                                    // BINUNICODE
                        {
                            int n = ReadInt(4);
                            stack.Add(Encoding.UTF8.GetString(data, p, n));
                            p += n;
                            break;
                        }
                    case 'G':                                                                    // BINFLOAT (big-endian double)
                        {
                            var b = new byte[8];
                            Array.Copy(data, p, b, 0, 8);
                            Array.Reverse(b);
                            stack.Add(BitConverter.ToDouble(b, 0));
                            p += 8;
                            break;
                        }
                    case '\x8a':                                                                 // LONG1 (little-endian two's complement)
                        {
                            int n = data[p++];
                            stack.Add(new BigInteger(data.AsSpan(p, n)));
                            p += n;
                            break;
                        }
                    case 'a': { var v = Pop(); ((List<object>)stack[^1]).Add(v); break; }          // APPEND
                    case 'e': { var items = PopToMark(); ((List<object>)stack[^1]).AddRange(items); break; } // APPENDS
                    case 'N': stack.Add(new object()); break;                                    // NONE (opaque)
                    case '\x88': stack.Add(true); break;                                         // NEWTRUE
                    case '\x89': stack.Add(false); break;                                        // NEWFALSE
                    case 't': stack.Add(PopToMark().ToArray()); break;                           // TUPLE
                    case '\x85': { var a = Pop(); stack.Add(new[] { a }); break; }               // TUPLE1
                    case '\x86': { var b = Pop(); var a = Pop(); stack.Add(new[] { a, b }); break; }
                    case '\x87': { var c = Pop(); var b = Pop(); var a = Pop(); stack.Add(new[] { a, b, c }); break; }
                    case 'R':                                                                    // REDUCE
                        {
                            var args = (object[])Pop();
                            var func = (Global)Pop();
                            stack.Add(Reduce(func, args));
                            break;
                        }
                    case 'Q':                                                                    // BINPERSID
                        {
                            var pid = (object[])Pop();
                            if (pid.Length < 3 || pid[0] as string != "storage")
                                throw new FormatException("Unsupported persistent id.");
                            // int64 storages hold only bookkeeping (BatchNorm num_batches_tracked); such tensors are left out of the result
                            if (pid[1] is Global { Name: not "FloatStorage" and not "LongStorage" } g)
                                throw new FormatException($"Unsupported storage type torch.{g.Name} (float32 only).");
                            stack.Add(new StorageRef((string)pid[2], pid[1] is Global { Name: "LongStorage" }));
                            break;
                        }
                    case 's':                                                                    // SETITEM
                        {
                            var v = Pop(); var k = Pop();
                            ((List<KeyValuePair<object, object>>)stack[^1]).Add(new(k, v));
                            break;
                        }
                    case 'u':                                                                    // SETITEMS
                        {
                            var items = PopToMark();
                            var dict = (List<KeyValuePair<object, object>>)stack[^1];
                            for (int i = 0; i + 1 < items.Count; i += 2) dict.Add(new(items[i], items[i + 1]));
                            break;
                        }
                    case 'b': Pop(); break;                                                      // BUILD: _metadata etc. ignored
                    case '.': end = p; return stack[^1];                                                  // STOP
                    default:
                        throw new FormatException($"Unsupported pickle opcode 0x{op:X2} at {p - 1}.");
                }
            }
        }

        private static object Reduce(Global func, object[] args)
        {
            switch (func.Module + "." + func.Name)
            {
                case "collections.OrderedDict":
                    return new List<KeyValuePair<object, object>>();
                case "torch._utils._rebuild_tensor_v2":
                    {
                        var storage = (StorageRef)args[0];
                        long offset = Convert.ToInt64(args[1], CultureInfo.InvariantCulture);
                        return new TensorRef(storage, offset, ToInts(args[2]), ToInts(args[3]));
                    }
                default:
                    throw new FormatException($"Unsupported pickle callable {func.Module}.{func.Name} (only plain state dictionaries are read).");
            }
        }

        private static int[] ToInts(object o) =>
            ((object[])o).Select(x => Convert.ToInt32(x, CultureInfo.InvariantCulture)).ToArray();
    }
}
