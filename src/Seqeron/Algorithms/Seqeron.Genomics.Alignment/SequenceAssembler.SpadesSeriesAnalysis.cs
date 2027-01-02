using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// spades.py --series-analysis <yaml>, ablab/spades v3.15.5: projects/spades/series_analysis.cpp (the SeriesAnalysis stage before PairInfoCount), projects/mts/contig_abundance.{hpp,cpp}
// (KmerProfileIndex, ProfileCounter, WinsoredMean), projects/mts/kmer_multiplicity_counter.cpp (the .kmm / .bpr index), ext/include/boomphf/BooPHF.h and utils/ph_map (their serialization).

/// <summary>
/// The k-mer multiplicity profiles of a sample series, the <c>kmer_mult</c> files of <c>spades.py --series-analysis</c> (written by <c>kmer_multiplicity_counter</c> of SPAdes' MTS tools):
/// for every canonical k-mer one multiplicity (0..65535) per sample.
/// </summary>
public sealed class SpadesKmerProfiles
{
    private readonly Dictionary<string, ushort[]> _profiles;

    private SpadesKmerProfiles(int k, int sampleCount, Dictionary<string, ushort[]> profiles)
    {
        K = k;
        SampleCount = sampleCount;
        _profiles = profiles;
    }

    /// <summary>The k-mer size of the index (<c>k</c> of the series config, independent of the assembly k).</summary>
    public int K { get; }

    /// <summary><c>sample_cnt</c>.</summary>
    public int SampleCount { get; }

    /// <summary>The number of k-mers with a profile.</summary>
    public int Count => _profiles.Count;

    /// <summary>The multiplicities of a k-mer (either strand), or null when it is not in the index.</summary>
    public IReadOnlyList<ushort>? Profile(string kmer)
    {
        ArgumentNullException.ThrowIfNull(kmer);
        return _profiles.GetValueOrDefault(Canonical(kmer.ToUpperInvariant()));
    }

    private static string Canonical(string kmer)
    {
        string rc = SequenceExtensions.ReverseComplementAcgt(kmer, 'N');
        return string.CompareOrdinal(kmer, rc) <= 0 ? kmer : rc;
    }

    private static void CheckShape(int k, int sampleCount)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 2);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(k, 128);
        ArgumentOutOfRangeException.ThrowIfLessThan(sampleCount, 1);
    }

    /// <summary>
    /// The combination rules of <c>kmer_multiplicity_counter -k k -n samples -s minSamples -m minMultiplicity</c> on the k-mer counts of every sample (the tool reads them from KMC databases):
    /// a k-mer is kept when at least <paramref name="minSamples"/> samples hold it and either more than one sample holds it or its total count exceeds <paramref name="minMultiplicity"/>;
    /// the stored multiplicity is the count modulo 65536 (<c>uint16</c>).
    /// </summary>
    /// <param name="sampleCounts">One dictionary per sample: k-mer -> count (&gt;= 0; 0 = absent; both strands of a k-mer are added up).</param>
    /// <param name="k">k-mer size (2..128).</param>
    /// <param name="minSamples"><c>-s</c>.</param>
    /// <param name="minMultiplicity"><c>-m</c> (default 5).</param>
    public static SpadesKmerProfiles Combine(IReadOnlyList<IReadOnlyDictionary<string, long>> sampleCounts, int k, int minSamples = 1, int minMultiplicity = 5)
    {
        ArgumentNullException.ThrowIfNull(sampleCounts);
        CheckShape(k, sampleCounts.Count);
        var totals = new Dictionary<string, long[]>(StringComparer.Ordinal);
        for (int s = 0; s < sampleCounts.Count; s++)
        {
            var sample = sampleCounts[s] ?? throw new ArgumentException($"Sample {s + 1} is null.", nameof(sampleCounts));
            foreach (var (kmer, count) in sample)
            {
                string key = kmer.ToUpperInvariant();
                if (key.Length != k || key.AsSpan().IndexOfAnyExcept("ACGT") >= 0)
                    throw new ArgumentException($"Sample {s + 1}: '{kmer}' is not a k-mer of {k.ToString(CultureInfo.InvariantCulture)} nucleotides.", nameof(sampleCounts));
                if (count < 0)
                    throw new ArgumentException($"Sample {s + 1}: the count of '{kmer}' is negative.", nameof(sampleCounts));
                if (count == 0) continue;
                key = Canonical(key);
                if (!totals.TryGetValue(key, out var v))
                {
                    v = new long[sampleCounts.Count];
                    totals.Add(key, v);
                }

                v[s] += count;
            }
        }

        var profiles = new Dictionary<string, ushort[]>(StringComparer.Ordinal);
        foreach (var (kmer, counts) in totals)
        {
            int samples = counts.Count(c => c > 0);
            if (samples >= minSamples && (samples > 1 || counts.Sum() > minMultiplicity))
                profiles.Add(kmer, counts.Select(c => unchecked((ushort)c)).ToArray());
        }

        return new SpadesKmerProfiles(k, sampleCounts.Count, profiles);
    }

    /// <summary>
    /// Reads <c>&lt;kmer_mult&gt;.kmm</c> (the offsets, the serialized k-mer index, then the k-mers in index order) and <c>&lt;kmer_mult&gt;.bpr</c> (the multiplicities). The minimal perfect hash
    /// is skipped: the k-mers are stored, so it is not needed.
    /// </summary>
    /// <param name="kmm">The bytes of the <c>.kmm</c> file.</param>
    /// <param name="bpr">The bytes of the <c>.bpr</c> file.</param>
    /// <param name="k">The k-mer size the index was built with.</param>
    /// <param name="sampleCount"><c>sample_cnt</c>.</param>
    /// <exception cref="FormatException">The files do not have the layout of an index of this shape.</exception>
    public static SpadesKmerProfiles Read(byte[] kmm, byte[] bpr, int k, int sampleCount)
    {
        ArgumentNullException.ThrowIfNull(kmm);
        ArgumentNullException.ThrowIfNull(bpr);
        CheckShape(k, sampleCount);
        int at = 0;
        FormatException Bad() => new("Not a k-mer multiplicity index (.kmm) of this k.");
        ulong Leb()
        {
            ulong value = 0;
            for (int shift = 0; shift < 70; shift += 7)
            {
                if (at >= kmm.Length) throw Bad();
                byte b = kmm[at++];
                value |= (ulong)(b & 0x7f) << shift;
                if ((b & 0x80) == 0) return value;
            }

            throw Bad();
        }

        long U64()
        {
            if (at + 8 > kmm.Length) throw Bad();
            long value = BinaryPrimitives.ReadInt64LittleEndian(kmm.AsSpan(at));
            at += 8;
            return value;
        }

        void Skip(long items, int size)
        {
            if (items < 0 || items > (kmm.Length - at) / size) throw Bad();
            at += (int)(items * size);
        }

        ulong count = Leb();
        if (count > (ulong)kmm.Length) throw Bad();
        var offsets = new ulong[count];
        for (int i = 0; i < offsets.Length; i++) offsets[i] = Leb();
        long segments = U64();
        if (segments < 0 || segments > kmm.Length) throw Bad();
        for (long s = 0; s < segments; s++)
        {
            Skip(8, 1);                       // gamma
            if (at + 4 > kmm.Length) throw Bad();
            int levels = BinaryPrimitives.ReadInt32LittleEndian(kmm.AsSpan(at));
            at += 4;
            Skip(16, 1);                      // last rank, element count
            if (levels < 0 || levels > 1000) throw Bad();
            for (int l = 0; l < levels; l++)
            {
                Skip(8, 1);                   // size
                Skip(U64(), 8);               // bit words
                Skip(U64(), 8);               // ranks
            }

            Skip(U64(), 24);                  // final hash
        }

        Skip(segments + 1, 8);
        long bytes = U64(), words = U64(), skip = U64();
        int width = (k + 31) / 32;
        long start = at - 8 + skip;
        if (words != width || bytes != (long)offsets.Length * width * 8 || start < at || start + bytes > kmm.Length) throw Bad();

        var profiles = new Dictionary<string, ushort[]>(offsets.Length, StringComparer.Ordinal);
        var kmer = new char[k];
        for (int i = 0; i < offsets.Length; i++)
        {
            var raw = kmm.AsSpan((int)start + i * width * 8, width * 8);
            for (int j = 0; j < k; j++)
                kmer[j] = "ACGT"[(int)(BinaryPrimitives.ReadUInt64LittleEndian(raw[(j / 32 * 8)..]) >> (j % 32 * 2)) & 3];
            if (offsets[i] > (ulong)bpr.Length / 2 || (long)offsets[i] + sampleCount > bpr.Length / 2)
                throw new FormatException("The profile file (.bpr) is shorter than the index needs.");
            var values = new ushort[sampleCount];
            for (int s = 0; s < sampleCount; s++)
                values[s] = BinaryPrimitives.ReadUInt16LittleEndian(bpr.AsSpan(2 * ((int)offsets[i] + s)));
            profiles[new string(kmer)] = values;
        }

        return new SpadesKmerProfiles(k, sampleCount, profiles);
    }

    /// <summary>
    /// The <c>.kmm</c> / <c>.bpr</c> pair that <c>spades-core</c> (and <see cref="Read"/>) loads. The index has one segment whose minimal perfect hash keeps every k-mer in the final
    /// hash map of BooPHF (empty bit levels), a valid serialized form that differs byte for byte from the files of <c>kmer_multiplicity_counter</c>.
    /// </summary>
    public (byte[] Kmm, byte[] Bpr) Write()
    {
        const double gamma = 2.0;
        const int levels = 25, page = 4096;
        var kmers = _profiles.Keys.OrderBy(x => x, StringComparer.Ordinal).ToList();
        int n = kmers.Count, width = (K + 31) / 32;
        using var kmm = new MemoryStream();
        using var writer = new BinaryWriter(kmm);
        void Leb(ulong value)
        {
            do
            {
                byte b = (byte)(value & 0x7f);
                value >>= 7;
                writer.Write((byte)(value != 0 ? b | 0x80 : b));
            }
            while (value != 0);
        }

        Leb((ulong)n);
        for (int i = 0; i < n; i++) Leb((ulong)i * (ulong)SampleCount);
        writer.Write(1UL);                          // segments
        writer.Write(gamma);
        writer.Write(levels);
        writer.Write(0UL);                          // last rank
        writer.Write((ulong)n);
        double domain = Math.Ceiling(n * gamma);
        double collision = 1.0 - Math.Pow((gamma * n - 1) / (gamma * n), Math.Max(0, n - 1));
        for (int level = 0; level < levels; level++)
        {
            ulong size = ((ulong)(domain * Math.Pow(collision, level)) + 63) / 64 * 64;
            if (size == 0) size = 64;
            writer.Write(size);
            ulong words = 1 + size / 64;
            writer.Write(words);
            writer.Write(new byte[checked((int)(words * 8))]);
            writer.Write(0UL);                      // ranks
        }

        writer.Write((ulong)n);
        var raw = new byte[n * width * 8];
        for (int i = 0; i < n; i++)
        {
            var packed = SequenceAssembler.SpadesPackedKmer(kmers[i]);
            for (int w = 0; w < width; w++) BinaryPrimitives.WriteUInt64LittleEndian(raw.AsSpan((i * width + w) * 8), packed[w]);
            var (high, low) = SequenceAssembler.SpadesKmerHash128(raw.AsSpan(i * width * 8, width * 8));
            writer.Write(high);
            writer.Write(low);
            writer.Write((ulong)i);
        }

        writer.Write(0UL);                          // segment starts
        writer.Write((ulong)n);
        writer.Write((ulong)raw.Length);
        writer.Write((ulong)width);
        long current = kmm.Position;
        long position = (current + page - 1 + 8) / page * page;
        writer.Write((ulong)(position - current));
        writer.Write(new byte[position - kmm.Position]);
        writer.Write(raw);
        writer.Flush();

        var bpr = new byte[2 * n * SampleCount];
        for (int i = 0; i < n; i++)
            for (int s = 0; s < SampleCount; s++)
                BinaryPrimitives.WriteUInt16LittleEndian(bpr.AsSpan(2 * (i * SampleCount + s)), _profiles[kmers[i]][s]);
        return (kmm.ToArray(), bpr);
    }
}

/// <summary>The three files of the series-analysis stage (<c>edges_sqn</c>, <c>edges_mpl</c>, <c>edge_fragments_mpl</c> of the config).</summary>
/// <param name="EdgesFasta">Every canonical edge of the graph as <c>&gt;NODE_&lt;edge id&gt;_length_&lt;bases&gt;</c>.</param>
/// <param name="EdgeProfiles">Per edge of at least <c>min_len</c> bases with a profile: <c>id length a1 ... an </c> (abundance per sample).</param>
/// <param name="EdgeFragmentProfiles">The same for every <c>frag_size</c> piece of every edge (names <c>id_SUBSTR(from,to)</c>; a piece that is the whole edge keeps its id).</param>
public sealed record SpadesSeriesAnalysisResult(string EdgesFasta, string EdgeProfiles, string EdgeFragmentProfiles);

public static partial class SequenceAssembler
{
    #region SPAdes --series-analysis

    private const float SpadesWinsorFraction = 0.05f;
    private const double SpadesMinEarmarkShare = 0.7;

    internal static ulong[] SpadesPackedKmer(string kmer) => SpadesKmerIndexOrder.Words(kmer);

    internal static (ulong High, ulong Low) SpadesKmerHash128(ReadOnlySpan<byte> packed) => SpadesKmerIndexOrder.Xxh3_128(packed);

    /// <summary>
    /// The <c>SeriesAnalysis</c> stage of <c>spades.py --series-analysis</c> on the graph that pair information is counted on (<see cref="AssembleDeBruijnSpadesPairInfo"/>,
    /// <c>--meta</c>): every canonical edge, and every <paramref name="fragmentSize"/> piece of it, gets per sample the winsorised mean (5 % on each side of <c>std::nth_element</c>) of the
    /// multiplicities of its k-mers that are in <paramref name="profiles"/>; a sequence where fewer than 70 % of the k-mers are found has no profile. The stage does not change the assembly.
    /// </summary>
    /// <param name="graph">The graph of the run.</param>
    /// <param name="profiles">The <c>kmer_mult</c> index of the config.</param>
    /// <param name="minLength"><c>min_len</c>: shorter edges and trailing pieces are skipped.</param>
    /// <param name="fragmentSize"><c>frag_size</c>.</param>
    /// <exception cref="ArgumentException">A sequence of exactly k - 1 bases is evaluated (<c>spades-core</c> aborts on it).</exception>
    public static SpadesSeriesAnalysisResult AnalyzeSpadesSeries(SpadesPairInfoResult graph, SpadesKmerProfiles profiles, int minLength, int fragmentSize)
    {
        ArgumentNullException.ThrowIfNull(graph);
        ArgumentNullException.ThrowIfNull(profiles);
        ArgumentOutOfRangeException.ThrowIfNegative(minLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(fragmentSize);        // frag_size 0 never advances in the reference
        var fasta = new StringBuilder();
        var whole = new StringBuilder();
        var fragments = new StringBuilder();
        foreach (var edge in SpadesEdgesInGraphOrder(graph))
        {
            string s = edge.Sequence;
            string id = (edge.Id + SpadesPairHashing.IdBias).ToString(CultureInfo.InvariantCulture);
            SpadesFastaRecord(fasta, $"NODE_{id}_length_{s.Length.ToString(CultureInfo.InvariantCulture)}", s);
            Print(whole, s, id, int.MaxValue);
            Print(fragments, s, id, fragmentSize);
        }

        return new SpadesSeriesAnalysisResult(fasta.ToString(), whole.ToString(), fragments.ToString());

        // PrintEdgeFragmentProfiles
        void Print(StringBuilder text, string s, string id, int split)
        {
            for (long i = 0; i < s.Length; i += split)
            {
                if (s.Length - i < minLength) break;
                int length = (int)Math.Min(split, s.Length - i);
                string name = length == s.Length ? id : $"{id}_SUBSTR({i.ToString(CultureInfo.InvariantCulture)},{(i + length).ToString(CultureInfo.InvariantCulture)})";
                var abundance = SpadesAbundance(profiles, s.Substring((int)i, length));
                if (abundance == null) continue;
                text.Append(name).Append(' ').Append(length.ToString(CultureInfo.InvariantCulture)).Append(' ');
                foreach (float value in abundance) text.Append(CppDouble(value)).Append(' ');
                text.Append('\n');
            }
        }
    }

    /// <summary><c>ProfileCounter::operator()</c> with the <c>TrivialClusterAnalyzer</c>.</summary>
    private static float[]? SpadesAbundance(SpadesKmerProfiles profiles, string sequence)
    {
        int k = profiles.K;
        if (sequence.Length < k - 1) return null;        // the reference divides by a wrapped-around count: share 0
        if (sequence.Length == k - 1)
            throw new ArgumentException($"spades-core aborts on a sequence of k - 1 = {(k - 1).ToString(CultureInfo.InvariantCulture)} bases (min_len must exceed it).", nameof(profiles));
        var found = new List<IReadOnlyList<ushort>>();
        for (int i = 0; i + k <= sequence.Length; i++)
            if (profiles.Profile(sequence.Substring(i, k)) is { } profile) found.Add(profile);
        double share = (double)found.Count / (sequence.Length - k + 1);
        if (XMath.Ls(share, SpadesMinEarmarkShare)) return null;

        var result = new float[profiles.SampleCount];
        var values = new ushort[found.Count];
        for (int sample = 0; sample < result.Length; sample++)
        {
            for (int i = 0; i < values.Length; i++) values[i] = found[i][sample];
            result[sample] = SpadesWinsoredMean(values);
        }

        return result;
    }

    /// <summary><c>WinsoredMeanImpl</c>.</summary>
    private static float SpadesWinsoredMean(ushort[] v)
    {
        int n = v.Length;
        int offset = (int)MathF.Ceiling(n * SpadesWinsorFraction);
        LibstdcxxSort.NthElement<ushort>(v, n - offset, static (a, b) => a < b);
        // a single k-mer: the reference reads outside the vector (undefined); the value itself is used
        if (offset < n)
            for (int i = 0; i < offset; i++)
            {
                v[i] = v[offset];
                v[n - i - 1] = v[n - offset - 1];
            }

        long sum = 0;
        foreach (ushort x in v) sum += x;
        return (float)sum / n;
    }

    /// <summary><c>ConstEdgeBegin(true)</c>: the canonical edges, vertex by vertex in vertex order, outgoing edges by id.</summary>
    private static IEnumerable<SpadesGraphEdge> SpadesEdgesInGraphOrder(SpadesPairInfoResult graph)
    {
        if (graph.Edges.Count == 0) yield break;
        var g = new SpadesDeGraph(graph.Edges);
        var byId = graph.Edges.ToDictionary(e => e.Id);
        var positions = graph.VertexPositions;
        foreach (string v in g.EdgeIds.SelectMany(e => new[] { g.Start(e), g.End(e) }).Distinct(StringComparer.Ordinal)
            .OrderBy(x => positions?.GetValueOrDefault(x, int.MaxValue) ?? 0).ThenBy(x => x, StringComparer.Ordinal))
            foreach (int e in g.Outgoing(v))
                if (e <= g.Conj(e)) yield return byId[e];
    }

    #endregion
}
