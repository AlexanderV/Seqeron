using System.Globalization;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public sealed partial class BioNexus
{
    // ------------------------------------------------------------- matrix ----

    private void MatrixCommand(string options)
    {
        if (Ntax.IsZero || Nchar.IsZero)
            throw new NexusException("Dimensions must be specified before matrix!");
        var matrix = _matrix = new PyDict<string, object>();
        int taxCount = 0;
        bool firstBlock = true;
        string refSeq = "";
        var lines = options.Split('\n').Select(PythonText.Strip).Where(l => l.Length > 0).ToList();
        int next = 0;
        string NextLine() => next < lines.Count ? lines[next++] : throw new PythonStopIterationException();
        while (true)
        {
            if (next >= lines.Count)
            {
                if (taxCount < Ntax)
                    throw new NexusException("Not enough taxa in matrix.");
                if (taxCount > Ntax)
                    throw new NexusException("Too many taxa in matrix.");
                break;
            }

            string line = lines[next++];
            taxCount++;
            if (taxCount > Ntax)
            {
                if (!Interleave)
                    throw new NexusException("Too many taxa in matrix - should matrix be interleaved?");
                taxCount = 1;
                firstBlock = false;
            }

            var lineChars = new NexusCharBuffer(line);
            string? id = QuoteStrip(lineChars.NextWord());
            line = PythonText.Strip(lineChars.Rest());
            string chars;
            if (Interleave)
            {
                chars = line.Length > 0 ? string.Concat(PythonText.Split(line)) : string.Concat(PythonText.Split(NextLine()));
            }
            else
            {
                var collected = new StringBuilder(string.Concat(PythonText.Split(line)));
                while (collected.Length < Nchar)
                    collected.Append(string.Concat(PythonText.Split(NextLine())));
                chars = collected.ToString();
            }

            object sequence;
            if (DataType != "standard")
            {
                if (_revAmbiguousValues is null)
                    throw new PythonAttributeErrorException();
                string seq = ReplaceParenthesizedAmbigs(chars, _revAmbiguousValues);
                EnsureAscii(seq);
                if (taxCount == 1)
                {
                    refSeq = seq;
                }
                else if (!string.IsNullOrEmpty(MatchChar))
                {
                    while (true)
                    {
                        int p = seq.IndexOf(MatchChar, StringComparison.Ordinal);
                        if (p == -1)
                            break;
                        if (p >= refSeq.Length)
                            throw new PythonIndexErrorException("index out of range");
                        if (refSeq[p] == MatchChar[0])
                            throw new PythonNonTerminationException("The match character stands in the first sequence at the same position: the loop of Biopython 1.88 never terminates.");
                        seq = seq[..p] + refSeq[p] + seq[(p + 1)..];
                    }
                }

                foreach (char c in seq)
                {
                    if (!_validCharacters.Contains(c, StringComparison.Ordinal) && c.ToString() != Gap && c.ToString() != Missing)
                        throw new NexusException($"Taxon {PyNone(id)}: Illegal character {c} in sequence {seq} (check dimensions/interleaving)");
                }

                sequence = seq;
            }
            else
            {
                var coded = new NexusStandardData(chars);
                foreach (var c in coded.Raw)
                {
                    foreach (char coding in c.Data)
                    {
                        if (!_validCharacters.Contains(coding, StringComparison.Ordinal) && coding.ToString() != Gap && coding.ToString() != Missing)
                            throw new NexusException($"Taxon {PyNone(id)}: Illegal character {coding} in sequence {coded} (check dimensions/interleaving)");
                    }
                }

                sequence = coded;
            }

            if (firstBlock)
            {
                _unalteredTaxLabels.Add(id!);
                id = UniqueLabel(matrix.Keys.ToList(), id!);
                matrix[id] = sequence;
                _taxLabels.Add(id);
            }
            else
            {
                id = UniqueLabel(_taxLabels.Take(taxCount - 1).ToList(), id!);
                string? present = CheckTaxLabels(id);
                if (string.IsNullOrEmpty(present))
                    throw new NexusException($"Taxon {id} not in first block of interleaved matrix. Check matrix dimensions and interleave.");
                if (matrix[present] is string existing && sequence is string more)
                    matrix[present] = existing + more;
                else
                    throw NexusStandardDataAddError();
            }
        }

        foreach (var kv in matrix.Items)
        {
            int length = kv.Value is string s ? s.Length : ((NexusStandardData)kv.Value).Count;
            if (Nchar != length)
                throw new NexusException($"Matrix Nchar {Nchar} does not match data length ({length}) for taxon {kv.Key}");
        }

        var keys = matrix.Keys.Order(StringComparer.Ordinal).ToList();
        var labels = _taxLabels.Order(StringComparer.Ordinal).ToList();
        if (!keys.SequenceEqual(labels))
            throw new ArgumentException("ERROR: TAXLABELS must be identical with MATRIX. Please Report this as a bug, and send in data file.");
    }

    private static Exception NexusStandardDataAddError()
    {
        try
        {
            NexusStandardData.Add();
        }
        catch (PythonTypeErrorException e)
        {
            return e;
        }

        return new InvalidOperationException();
    }

    private static string PyNone(string? s) => s ?? "None";

    // Seq(text) encodes ASCII
    private static void EnsureAscii(string text)
    {
        int position = 0;
        for (int i = 0; i < text.Length; i++, position++)
        {
            char c = text[i];
            if (c <= 127)
                continue;
            int code = char.IsHighSurrogate(c) && i + 1 < text.Length && char.IsLowSurrogate(text[i + 1]) ? char.ConvertToUtf32(c, text[i + 1]) : c;
            string shown = PythonText.EscapeCodePoint(code);
            throw new ArgumentException($"'ascii' codec can't encode character '{shown}' in position {position}: ordinal not in range(128)");
        }
    }

    // _replace_parenthesized_ambigs
    private static string ReplaceParenthesizedAmbigs(string seq, Dictionary<string, string> rev)
    {
        int opening = seq.IndexOf('(', StringComparison.Ordinal);
        while (opening > -1)
        {
            int closing = seq.IndexOf(')', StringComparison.Ordinal);
            if (closing < 0)
                throw new NexusException("Missing closing parenthesis in: " + seq);
            if (closing < opening)
                throw new NexusException("Missing opening parenthesis in: " + seq);
            var chars = seq[(opening + 1)..closing].ToCharArray();
            Array.Sort(chars);
            string ambig = new(chars);
            string upper = ambig.ToUpperInvariant();
            if (!rev.TryGetValue(upper, out var code))
                throw new KeyNotFoundException(PythonText.ReprString(upper));
            if (ambig != upper)
                code = code.ToLowerInvariant();
            seq = seq[..opening] + code + seq[(closing + 1)..];
            opening = seq.IndexOf('(', StringComparison.Ordinal);
        }

        return seq;
    }

    // ------------------------------------------------------------- writing ----

    /// <summary><c>nexus.add_sequence(name, sequence)</c>: appends a row (a shorter row is padded with the missing symbol, a longer one widens the matrix with gaps).</summary>
    /// <exception cref="NexusException">An empty name ("New sequence must have a name").</exception>
    public void AddSequence(string name, string sequence)
    {
        ArgumentNullException.ThrowIfNull(name);
        ArgumentNullException.ThrowIfNull(sequence);
        if (name.Length == 0)
            throw new NexusException("New sequence must have a name");
        BigInteger diff = Nchar - PythonText.Length(sequence);
        if (diff < 0)
            InsertGap((long)Nchar, (long)-diff);
        else if (diff > 0)
            sequence += string.Concat(Enumerable.Repeat(Missing, (int)diff));
        string unique = _taxLabels.Contains(name) ? UniqueLabel(_taxLabels, name) : name;
        if (_matrix is null)
            throw new PythonTypeErrorException("argument of type 'NoneType' is not iterable");
        if (_matrix.ContainsKey(unique))
            throw new ArgumentException("ERROR. There is a discrepancy between taxlabels and matrix keys. Report this as a bug.");
        EnsureAscii(sequence);
        _matrix[unique] = sequence;
        Ntax++;
        _taxLabels.Add(unique);
        _unalteredTaxLabels.Add(name);
    }

    /// <summary><c>nexus.insert_gap(pos, n, leftgreedy)</c>: adds <paramref name="n"/> gap columns at <paramref name="pos"/> and adjusts the character sets, partitions and labels.</summary>
    public void InsertGap(long pos, long n = 1, bool leftGreedy = false)
    {
        if (pos < 0 || pos > Nchar)
            throw new NexusException($"Illegal gap position: {pos}");
        if (n == 0)
            return;
        var rows = _taxLabels.Select(t => _matrix![t].ToString()!).ToList();
        int columns = rows.Count == 0 ? 0 : rows.Min(r => r.Length);
        var rebuilt = new PyDict<string, object>();
        string gaps = new('-', (int)n);
        for (int i = 0; i < rows.Count; i++)
        {
            string r = rows[i][..columns];
            int at = (int)Math.Min(pos, columns);
            rebuilt[_taxLabels[i]] = r[..at] + gaps + r[at..];
        }

        _matrix = rebuilt;
        Nchar += n;
        foreach (string key in _charSets.Keys.ToList())
            _charSets[key] = AdjustSet(_charSets[key], pos, n, leftGreedy);
        foreach (var p in _charPartitions.Values)
        {
            foreach (string key in p.Keys.ToList())
                p[key] = AdjustSet(p[key], pos, n, leftGreedy);
        }

        _charLabels = AdjustCharLabels(null, Enumerable.Repeat(pos, (int)n).ToList());
    }

    private static List<long> AdjustSet(List<long> set, long x, long d, bool leftGreedy)
    {
        set.Sort();
        int addPos = 0;
        for (int i = 0; i < set.Count; i++)
        {
            long c = set[i];
            if (c >= x)
                set[i] = c + d;
            if (c == x && (leftGreedy || (i > 0 && set[i - 1] == c - 1)))
                addPos = i;
        }

        if (addPos > 0)
            set.InsertRange(addPos, Enumerable.Range(0, (int)d).Select(k => x + k));
        return set;
    }

    private PyDict<long, string?>? AdjustCharLabels(IReadOnlyList<long>? exclude, List<long>? insert)
    {
        bool hasExclude = exclude is { Count: > 0 };
        bool hasInsert = insert is { Count: > 0 };
        if (hasExclude && hasInsert)
            throw new NexusException("Can't exclude and insert at the same time");
        if (_charLabels is not { Count: > 0 })
            return null;
        var labels = _charLabels.Keys.Order().ToList();
        var result = new PyDict<long, string?>();
        if (hasExclude)
        {
            var ex = exclude!.Order().ToList();
            ex.Add(long.MaxValue);
            int exCount = 0;
            foreach (long c in labels)
            {
                if (exclude!.Contains(c))
                    continue;
                while (c > ex[exCount])
                    exCount++;
                result[c - exCount] = _charLabels[c];
            }
        }
        else if (hasInsert)
        {
            var ins = insert!.Order().ToList();
            ins.Add(long.MaxValue);
            int inCount = 0;
            foreach (long c in labels)
            {
                while (c >= ins[inCount])
                    inCount++;
                result[c + inCount] = _charLabels[c];
            }
        }
        else
        {
            return _charLabels;
        }

        return result;
    }

    private Dictionary<string, string> CropMatrix(IReadOnlyList<long> exclude, IReadOnlyList<string> delete)
    {
        var missing = delete.Where(t => string.IsNullOrEmpty(CheckTaxLabels(t))).ToList();
        if (missing.Count > 0)
            throw new NexusException($"Unknown taxa: {string.Join(", ", delete.Distinct().Except(_taxLabels))}");
        var undelete = _taxLabels.Where(t => _matrix!.ContainsKey(t) && !delete.Contains(t)).ToList();
        var result = new Dictionary<string, string>();
        if (undelete.Count == 0)
            return result;
        var rows = undelete.Select(k => _matrix![k].ToString()!).ToList();
        int columns = rows.Min(r => r.Length);
        var kept = Enumerable.Range(0, columns).Where(i => !exclude.Contains(i)).ToList();
        for (int k = 0; k < undelete.Count; k++)
            result[undelete[k]] = new string([.. kept.Select(i => rows[k][i])]);
        return result;
    }

    /// <summary>
    /// <c>nexus.write_nexus_data(handle, ...)</c>: the data block (and, with <paramref name="appendSets"/>, the sets / codons blocks) as text. Returns null where Biopython writes nothing (no matrix).
    /// </summary>
    /// <param name="interleave">Interleaved matrix (blocks of <paramref name="blockSize"/> or 70 columns).</param>
    /// <param name="exclude">Excluded character positions (0-based).</param>
    /// <param name="delete">Taxa to leave out.</param>
    /// <param name="blockSize">Columns per block (default: 70 interleaved, else all).</param>
    /// <param name="interleaveByPartition">Name of a character partition: one block per subset.</param>
    /// <param name="comment">A <c>[comment]</c> line after the <c>#NEXUS</c> line.</param>
    /// <param name="omitNexus">Leave out the <c>#NEXUS</c> line.</param>
    /// <param name="appendSets">Append the sets / codons blocks.</param>
    /// <param name="mrBayes">MrBayes-safe names.</param>
    /// <param name="codonsBlock">Write the codon positions as an own block.</param>
    /// <exception cref="NexusException">Unknown taxa or an unknown partition.</exception>
    public string? WriteNexusData(bool interleave = false, IReadOnlyList<long>? exclude = null, IReadOnlyList<string>? delete = null, int? blockSize = null, string? interleaveByPartition = null,
        string? comment = null, bool omitNexus = false, bool appendSets = true, bool mrBayes = false, bool codonsBlock = true)
    {
        exclude ??= [];
        delete ??= [];
        if (_matrix is not { Count: > 0 })
            return null;
        if (delete.Any(t => string.IsNullOrEmpty(CheckTaxLabels(t))))
            throw new NexusException($"Unknown taxa: {string.Join(", ", delete.Distinct().Except(_taxLabels))}");
        PyDict<string, List<long>>? newPartition = null;
        List<string>? names = null;
        if (!string.IsNullOrEmpty(interleaveByPartition))
        {
            if (!_charPartitions.TryGetValue(interleaveByPartition, out var partition))
                throw new NexusException($"Unknown partition: {PythonText.ReprString(interleaveByPartition)}");
            names = SortKeysByValues(partition);
            newPartition = new PyDict<string, List<long>>();
            foreach (string p in partition.Keys)
                newPartition[p] = partition[p].Where(c => !exclude.Contains(c)).ToList();
        }

        var undelete = _taxLabels.Where(t => _matrix.ContainsKey(t) && !delete.Contains(t)).ToList();
        var cropped = CropMatrix(exclude, delete);
        if (undelete.Count == 0)
            throw new PythonIndexErrorException("list index out of range");
        int ntaxAdjusted = undelete.Count;
        int ncharAdjusted = cropped[undelete[0]].Length;
        if (undelete[0].Length == 0)
            return null;
        var fh = new StringBuilder();
        if (!omitNexus)
            fh.Append("#NEXUS\n");
        if (!string.IsNullOrEmpty(comment))
            fh.Append('[').Append(comment).Append("]\n");
        fh.Append("begin data;\n");
        fh.Append(CultureInfo.InvariantCulture, $"dimensions ntax={ntaxAdjusted} nchar={ncharAdjusted};\n");
        fh.Append("format datatype=").Append(DataType);
        if (RespectCase)
            fh.Append(" respectcase");
        if (Missing.Length > 0)
            fh.Append(" missing=").Append(Missing);
        if (Gap.Length > 0)
            fh.Append(" gap=").Append(Gap);
        if (!string.IsNullOrEmpty(MatchChar))
            fh.Append(" matchchar=").Append(MatchChar);
        if (!string.IsNullOrEmpty(Labels))
            fh.Append(" labels=").Append(Labels);
        if (!string.IsNullOrEmpty(Equate))
            fh.Append(" equate=").Append(Equate);
        if (interleave || !string.IsNullOrEmpty(interleaveByPartition))
            fh.Append(" interleave");
        fh.Append(";\n");
        if (_charLabels is { Count: > 0 })
        {
            var newLabels = AdjustCharLabels(exclude, null)!;
            fh.Append("charlabels ").Append(string.Join(", ", newLabels.Keys.Order().Select(k => $"{k + 1} {SafeName(PyNone(newLabels[k]))}"))).Append(";\n");
        }

        fh.Append("matrix\n");
        BigInteger block = blockSize ?? 0;
        if (block.IsZero)
            block = interleave ? 70 : Nchar;
        int nameLength = undelete.Max(t => PythonText.Length(SafeName(t, mrBayes)));
        if (names is not null)
        {
            int seek = 0;
            foreach (string p in names)
            {
                fh.Append('[').Append(interleaveByPartition).Append(": ").Append(p).Append("]\n");
                int count = newPartition![p].Count;
                if (count > 0)
                {
                    foreach (string taxon in undelete)
                        fh.Append(PythonText.PadRight(SafeName(taxon, mrBayes), nameLength + 1)).Append(Slice(cropped[taxon], seek, seek + count)).Append('\n');
                    fh.Append('\n');
                }
                else
                {
                    fh.Append("[empty]\n\n");
                }

                seek += count;
            }
        }
        else if (interleave)
        {
            for (int seek = 0; seek < ncharAdjusted; seek += (int)block)
            {
                foreach (string taxon in undelete)
                    fh.Append(PythonText.PadRight(SafeName(taxon, mrBayes), nameLength + 1)).Append(Slice(cropped[taxon], seek, seek + (int)block)).Append('\n');
                fh.Append('\n');
            }
        }
        else
        {
            foreach (string taxon in undelete)
            {
                if (block < ncharAdjusted)
                    fh.Append(SafeName(taxon, mrBayes)).Append('\n');
                else
                    fh.Append(PythonText.PadRight(SafeName(taxon, mrBayes), nameLength + 1));
                string seq = cropped[taxon];
                for (long seek = 0; seek < ncharAdjusted; seek += (long)block)
                    fh.Append(Slice(seq, (int)seek, (int)Math.Min(seek + (long)block, int.MaxValue))).Append('\n');
            }
        }

        fh.Append(";\nend;\n");
        if (appendSets)
        {
            if (codonsBlock)
            {
                fh.Append(AppendSets(exclude, delete, mrBayes, includeCodons: false, codonsOnly: false));
                fh.Append(AppendSets(exclude, delete, mrBayes, includeCodons: true, codonsOnly: true));
            }
            else
            {
                fh.Append(AppendSets(exclude, delete, mrBayes, includeCodons: true, codonsOnly: false));
            }
        }

        return fh.ToString();
    }

    private static string Slice(string s, int start, int end)
    {
        start = Math.Min(start, s.Length);
        end = Math.Min(end, s.Length);
        return end > start ? s[start..end] : "";
    }

    // sorted((pn for pn in p if p[pn]), key=lambda pn: p[pn]): the non-empty subsets by their index lists (lexicographic, stable)
    private static List<string> SortKeysByValues(PyDict<string, List<long>> p)
    {
        var keys = p.Keys.Where(k => p[k].Count > 0).ToList();
        return [.. keys.OrderBy(k => p[k], Comparer<List<long>>.Create(CompareLists))];
    }

    private static List<string> SortKeysByValues(PyDict<string, List<string>> p)
    {
        var keys = p.Keys.Where(k => p[k].Count > 0).ToList();
        return [.. keys.OrderBy(k => p[k], Comparer<List<string>>.Create((a, b) => CompareSeq(a, b, string.CompareOrdinal)))];
    }

    private static int CompareLists(List<long> a, List<long> b) => CompareSeq(a, b, (x, y) => x.CompareTo(y));

    private static int CompareSeq<T>(List<T> a, List<T> b, Func<T, T, int> cmp)
    {
        for (int i = 0; i < Math.Min(a.Count, b.Count); i++)
        {
            int c = cmp(a[i], b[i]);
            if (c != 0)
                return c;
        }

        return a.Count.CompareTo(b.Count);
    }

    /// <summary><c>nexus.append_sets(...)</c>: the sets block (charsets, taxsets, character and taxon partitions) or, with <paramref name="codonsOnly"/>, the codons block; empty when there is nothing to write.</summary>
    public string AppendSets(IReadOnlyList<long>? exclude = null, IReadOnlyList<string>? delete = null, bool mrBayes = false, bool includeCodons = true, bool codonsOnly = false)
    {
        exclude ??= [];
        delete ??= [];
        if (_charSets.Count == 0 && _taxSets.Count == 0 && _charPartitions.Count == 0)
            return "";
        var setsb = new List<string> { codonsOnly ? "\nbegin codons" : "\nbegin sets" };
        long offset = 0;
        var offList = new List<long>();
        for (long c = 0; c < Nchar; c++)
        {
            if (exclude.Contains(c))
            {
                offset++;
                offList.Add(-1);
            }
            else
            {
                offList.Add(c - offset);
            }
        }

        if (!codonsOnly)
        {
            foreach (var kv in _charSets.Items)
            {
                var cset = kv.Value.Where(c => !exclude.Contains(c)).Select(c => OffsetAt(offList, c)).ToList();
                if (cset.Count > 0)
                    setsb.Add($"charset {SafeName(kv.Key)} = {Compact(cset)}");
            }

            foreach (var kv in _taxSets.Items)
            {
                var tset = kv.Value.Where(t => !delete.Contains(t)).Select(t => SafeName(t, mrBayes)).ToList();
                if (tset.Count > 0)
                    setsb.Add($"taxset {SafeName(kv.Key)} = {string.Join(' ', tset)}");
            }
        }

        foreach (var kv in _charPartitions.Items)
        {
            string n = kv.Key;
            var p = kv.Value;
            if (!includeCodons && n == "codonpositions")
                continue;
            if (codonsOnly && n != "codonpositions")
                continue;
            var names = SortKeysByValues(p);
            var newPartition = new PyDict<string, List<long>>();
            foreach (string sn in names)
            {
                var nsp = p[sn].Where(c => !exclude.Contains(c)).Select(c => OffsetAt(offList, c)).ToList();
                if (nsp.Count > 0)
                    newPartition[sn] = nsp;
            }

            if (newPartition.Count > 0)
            {
                string command = includeCodons && n == "codonpositions" ? "codonposset" : "charpartition";
                setsb.Add($"{command} {SafeName(n)} = {string.Join(", ", names.Where(newPartition.ContainsKey).Select(sn => $"{sn}: {Compact(newPartition[sn])}"))}");
            }
        }

        foreach (var kv in _taxPartitions.Items)
        {
            var p = kv.Value;
            var names = SortKeysByValues(p);
            var newPartition = new PyDict<string, List<string>>();
            foreach (string sn in names)
            {
                var nsp = p[sn].Where(t => !delete.Contains(t)).ToList();
                if (nsp.Count > 0)
                    newPartition[sn] = nsp;
            }

            if (newPartition.Count > 0)
                setsb.Add($"taxpartition {SafeName(kv.Key)} = {string.Join(", ", names.Where(newPartition.ContainsKey).Select(sn => $"{SafeName(sn)}: {string.Join(' ', newPartition[sn].Select(x => SafeName(x)))}"))}");
        }

        setsb.Add("end;\n");
        return setsb.Count == 2 ? "" : string.Join(";\n", setsb);
    }

    // offlist[c] with Python's negative indexing
    private static long OffsetAt(List<long> list, long c)
    {
        long i = c < 0 ? c + list.Count : c;
        return i >= 0 && i < list.Count ? list[(int)i] : throw new PythonIndexErrorException("list index out of range");
    }

    // _compact4nexus
    private static string Compact(List<long> original)
    {
        if (original.Count == 0)
            return "";
        var distinct = original.Distinct().Order().Select(v => (double)v).ToList();
        var shortList = new List<string>();
        var clist = new List<double>(distinct) { distinct[^1] + 0.5 };
        while (clist.Count > 1)
        {
            double step = 1;
            for (int i = 0; i < clist.Count; i++)
            {
                double x = clist[i];
                if (x == clist[0] + (i * step))
                    continue;
                if (i == 1 && clist.Count > 3 && clist[i + 1] - x == x - clist[0])
                {
                    step = x - clist[0];
                    continue;
                }

                var sub = clist.Take(i).ToList();
                if (sub.Count == 1)
                    shortList.Add(((long)(sub[0] + 1)).ToString(CultureInfo.InvariantCulture));
                else if (step == 1)
                    shortList.Add($"{(long)(sub[0] + 1)}-{(long)(sub[^1] + 1)}");
                else
                    shortList.Add($"{(long)(sub[0] + 1)}-{(long)(sub[^1] + 1)}\\{(long)step}");
                clist = clist[i..];
                break;
            }
        }

        return string.Join(' ', shortList);
    }
}
