using System.Globalization;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>ALT contigs (<c>.alt</c>) and the on-disk index of <c>bwa index</c> (lh3/bwa v0.7.17 <c>bntseq.c</c>, <c>bwt.c</c>, <c>bwa.c</c>).</summary>
public sealed partial class BwaMemIndex
{
    private const int MaxAnnotationLine = 8191;

    private readonly string[] _annotations;     // bntann1_t::anno, "" when there is none
    private readonly bool[] _isAlt;             // bntann1_t::is_alt
    private readonly (long Offset, int Length)[] _holes;   // bntamb1_t (.amb): the runs of ambiguous bases

    private BwaMemIndex(string[] names, int[] lengths, string[] annotations, bool[] isAlt, byte[] pac, long lPac, uint[] bwtData, long[] sa, long saInterval, long primary, long[] l2, (long Offset, int Length)[] holes)
    {
        _holes = holes;
        _names = names;
        _lengths = lengths;
        _offsets = Offsets(lengths);
        _annotations = annotations;
        _isAlt = isAlt;
        _pac = pac;
        _lPac = lPac;
        _bwtData = bwtData;
        _sa = sa;
        _saInterval = saInterval;
        _primary = primary;
        l2.CopyTo(_l2, 0);
    }

    /// <summary>Is the reference sequence an ALT contig?</summary>
    public bool IsAltContig(int id) => _isAlt[id];

    /// <summary>The FASTA header comment of a reference sequence as <c>bwa</c> keeps it ("" when there is none).</summary>
    public string ReferenceComment(int id) => _annotations[id];

    /// <summary>A FASTA header comment after the round trip through the <c>.ann</c> file (<c>add1</c>, <c>bns_dump</c>, <c>bns_restore_core</c>).</summary>
    private static string Annotation(string? comment)
    {
        if (string.IsNullOrEmpty(comment)) return "";
        string line = " " + comment;
        if (line.Length > MaxAnnotationLine) line = line[..MaxAnnotationLine];
        return line == " (null)" ? "" : line[1..];
    }

    private static bool[] AltFlags(string[] names, IEnumerable<string>? altContigs)
    {
        var flags = new bool[names.Length];
        if (altContigs == null) return flags;
        var byName = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < names.Length; i++) byName[names[i]] = i;        // a repeated name keeps the last sequence, as kh_put does
        foreach (string name in altContigs)
            if (byName.TryGetValue(name, out int i)) flags[i] = true;
        return flags;
    }

    /// <summary>
    /// The contig names of a <c>bwa</c> <c>.alt</c> file (a SAM file of the ALT contigs): the first field of every line that does not start with <c>@</c>. As in <c>bwa</c> a last field that is not
    /// followed by a tab or a line break is not read.
    /// </summary>
    public static IReadOnlyList<string> ParseAltFile(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var names = new List<string>();
        int start = 0;
        int i;
        while (start < text.Length && (i = text.AsSpan(start).IndexOfAny('\t', '\n', '\r')) >= 0)
        {
            string name = text.Substring(start, i);
            if (name.Length != 0 && name[0] != '@') names.Add(name);
            int end = text.IndexOf('\n', start + i);       // the rest of the line is skipped
            start = end < 0 ? text.Length : end + 1;
        }

        return names;
    }

    /// <summary>
    /// Reads an index written by <c>bwa index</c>: <c>PREFIX.bwt</c>, <c>.sa</c>, <c>.pac</c>, <c>.ann</c>, <c>.amb</c> and, when present, <c>.alt</c> (<c>bwa_idx_load</c>; <c>PREFIX.64.*</c> is
    /// preferred when <c>PREFIX.64.bwt</c> exists). The files are kept in their own layout, as <c>bwa</c> keeps them, so large references (beyond 2^32 rows) can be loaded.
    /// </summary>
    /// <param name="prefix">The index prefix (the FASTA path given to <c>bwa index</c>, or its <c>-p</c>).</param>
    /// <param name="ignoreAlt"><c>-j</c>: do not read the <c>.alt</c> file.</param>
    /// <exception cref="FileNotFoundException">A file is missing.</exception>
    /// <exception cref="InvalidDataException">The files are malformed or inconsistent.</exception>
    public static BwaMemIndex Load(string prefix, bool ignoreAlt = false)
    {
        ArgumentException.ThrowIfNullOrEmpty(prefix);
        if (File.Exists(prefix + ".64.bwt")) prefix += ".64";

        // .ann: "l_pac n_seqs seed", then per sequence "gi name[ comment]" and "offset length n_ambs"
        var ann = new FieldReader(Encoding.UTF8.GetString(File.ReadAllBytes(prefix + ".ann")), prefix + ".ann");
        long lPac = ann.Number();
        int count = checked((int)ann.Number());
        ann.Number();
        if (lPac <= 0 || count <= 0) throw new InvalidDataException($"{prefix}.ann: empty reference.");
        var names = new string[count];
        var lengths = new int[count];
        var annotations = new string[count];
        long total = 0;
        for (int i = 0; i < count; i++)
        {
            ann.Number();
            names[i] = ann.Word();
            string line = ann.RestOfLine();
            if (line.Length > MaxAnnotationLine) line = line[..MaxAnnotationLine];
            annotations[i] = line.Length > 1 && line != " (null)" ? line[1..] : "";
            long offset = ann.Number();
            lengths[i] = checked((int)ann.Number());
            ann.Number();
            if (offset != total) throw new InvalidDataException($"{prefix}.ann: inconsistent offsets.");
            total += lengths[i];
        }

        if (total != lPac) throw new InvalidDataException($"{prefix}.ann: the sequence lengths do not add up.");

        // .amb: "l_pac n_seqs n_holes", then the runs of ambiguous bases (XN of bwa bwasw)
        var amb = new FieldReader(Encoding.UTF8.GetString(File.ReadAllBytes(prefix + ".amb")), prefix + ".amb");
        if (amb.Number() != lPac || amb.Number() != count) throw new InvalidDataException($"{prefix}: inconsistent .ann and .amb files.");
        var holes = new (long Offset, int Length)[checked((int)amb.Number())];
        for (int i = 0; i < holes.Length; i++)
        {
            holes[i] = (amb.Number(), checked((int)amb.Number()));
            amb.Word();
        }

        // .pac: the forward sequence, 4 bases per byte
        var pac = new byte[(lPac + 3) / 4];
        using (var file = File.OpenRead(prefix + ".pac"))
        {
            if (file.Length < pac.Length) throw new InvalidDataException($"{prefix}.pac is truncated.");
            file.ReadExactly(pac);
        }

        // .bwt: primary, L2[1..4], then the BWT with its counts
        long n = 2 * lPac;
        long primary;
        var l2 = new long[5];
        uint[] bwtData;
        using (var file = File.OpenRead(prefix + ".bwt"))
        {
            if (file.Length != 40 + 4 * BwtWords(n)) throw new InvalidDataException($"{prefix}.bwt has an unexpected size.");
            var head = ReadValues<long>(file, 5);
            primary = head[0];
            Array.Copy(head, 1, l2, 1, 4);
            bwtData = ReadValues<uint>(file, BwtWords(n));
        }

        if (primary <= 0 || primary > n || l2[4] != n) throw new InvalidDataException($"{prefix}.bwt does not belong to this reference.");
        long at = bwtData.Length - 8;
        for (int c = 0; c < 4; c++, at += 2)
            if ((long)(bwtData[at] | (ulong)bwtData[at + 1] << 32) != l2[c + 1] - l2[c]) throw new InvalidDataException($"{prefix}.bwt: the base counts are inconsistent.");

        // .sa: primary, 4 skipped values, sa_intv, seq_len, then every sa_intv-th value without the first
        long interval;
        long[] sa;
        using (var file = File.OpenRead(prefix + ".sa"))
        {
            if (file.Length < 56) throw new InvalidDataException($"{prefix}.sa is truncated.");
            var head = ReadValues<long>(file, 7);
            interval = head[5];
            if (head[0] != primary || head[6] != n || interval <= 0 || !BitOperations.IsPow2(interval) || file.Length < 56 + 8 * (n / interval))
                throw new InvalidDataException($"{prefix}.sa: SA-BWT inconsistency.");
            sa = new long[n / interval + 1];
            sa[0] = -1;
            file.ReadExactly(MemoryMarshal.AsBytes(sa.AsSpan(1)));
        }

        IReadOnlyList<string>? alt = !ignoreAlt && File.Exists(prefix + ".alt") ? ParseAltFile(Encoding.UTF8.GetString(File.ReadAllBytes(prefix + ".alt"))) : null;
        return new BwaMemIndex(names, lengths, annotations, AltFlags(names, alt), pac, lPac, bwtData, sa, interval, primary, l2, holes);
    }

    /// <summary>Reads <paramref name="count"/> little-endian values (in pieces: a <c>.bwt</c> can exceed 2 GB).</summary>
    private static T[] ReadValues<T>(Stream stream, long count) where T : unmanaged
    {
        var values = new T[count];
        const int chunk = 1 << 24;
        for (long done = 0; done < count; done += chunk)
            stream.ReadExactly(MemoryMarshal.AsBytes(values.AsSpan((int)done, (int)Math.Min(chunk, count - done))));
        return values;
    }

    /// <summary>The <c>fscanf</c> reads of the <c>.ann</c> / <c>.amb</c> text files.</summary>
    private sealed class FieldReader(string text, string path)
    {
        private int _at;

        public string Word()
        {
            while (_at < text.Length && char.IsWhiteSpace(text[_at])) _at++;
            int start = _at;
            while (_at < text.Length && !char.IsWhiteSpace(text[_at])) _at++;
            return _at > start ? text[start.._at] : throw new InvalidDataException($"{path}: unexpected end of file.");
        }

        public long Number() => long.TryParse(Word(), NumberStyles.Integer, CultureInfo.InvariantCulture, out long v) && v >= 0 ? v : throw new InvalidDataException($"{path}: parse error.");

        public string RestOfLine()
        {
            int end = text.IndexOf('\n', _at);
            if (end < 0) throw new InvalidDataException($"{path}: unexpected end of file.");
            string line = text[_at..end];
            _at = end + 1;
            return line;
        }
    }
}
