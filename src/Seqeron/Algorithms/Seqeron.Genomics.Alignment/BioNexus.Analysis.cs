using System.Globalization;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>One taxon of a NEXUS matrix as Python holds it: <c>Seq</c> (a plain row) or <c>StandardData</c> (a row of the <c>standard</c> datatype), and <c>str(row)</c>.</summary>
/// <param name="Taxon">The taxon label.</param>
/// <param name="Sequence"><c>str(row)</c>.</param>
/// <param name="PythonType">The type name of the row: <c>Seq</c> or <c>StandardData</c>.</param>
public sealed record NexusMatrixRow(string Taxon, string Sequence, string PythonType);

/// <summary>A plain Python <c>str</c> as a matrix row (what <c>bootstrap</c> returns for a matrix that is not made of <c>Seq</c> objects).</summary>
internal sealed record PythonStr(string Value)
{
    public override string ToString() => Value;
}

/// <summary>A dictionary of taxon to row as <c>Nexus.matrix</c> / <c>crop_matrix(...)</c> / <c>bootstrap(...)</c> return it (insertion ordered; an empty one is falsy, as in Python).</summary>
public sealed class NexusMatrix
{
    internal NexusMatrix(PyDict<string, object> rows) => Rows = rows;

    internal PyDict<string, object> Rows { get; }

    /// <summary><c>len(matrix)</c>.</summary>
    public int Count => Rows.Count;

    /// <summary>The rows in dictionary order.</summary>
    public IReadOnlyList<NexusMatrixRow> Items => [.. Rows.Items.Select(kv => new NexusMatrixRow(kv.Key, kv.Value.ToString()!, kv.Value switch { string => "Seq", PythonStr => "str", _ => "StandardData" }))];

    /// <summary>A matrix of plain sequences (<c>Seq</c>).</summary>
    /// <param name="rows">The taxon labels and sequences.</param>
    public static NexusMatrix FromSequences(IEnumerable<KeyValuePair<string, string>> rows)
    {
        var dict = new PyDict<string, object>();
        foreach (var kv in rows)
            dict[kv.Key] = kv.Value;
        return new NexusMatrix(dict);
    }
}

// The analysis helpers of Bio.Nexus.Nexus.Nexus: constant, cstatus, weighted_stepmatrix, crop_matrix, bootstrap, export_phylip, export_fasta and combine.
public sealed partial class BioNexus
{
    private const string NoAmbiguousValues = "'Nexus' object has no attribute 'ambiguous_values'";

    /// <summary><c>nexus.options[key] = value</c>: sets an option of the <c>options</c> command (<c>gapmode</c> is the one the helpers read).</summary>
    /// <param name="key">The option name.</param>
    /// <param name="value">The value (null for <c>None</c>).</param>
    public void SetOption(string key, string? value) => _options[key] = value;

    private PyDict<string, object>? PickMatrix(NexusMatrix? given) => given is { Count: > 0 } ? given.Rows : _matrix;

    private static bool InMatrix(PyDict<string, object>? matrix, string taxon) => matrix is null ? throw new PythonTypeErrorException("argument of type 'NoneType' is not iterable") : matrix.ContainsKey(taxon);

    private static int RowLength(object row) => row switch { string s => s.Length, PythonStr p => p.Value.Length, _ => ((NexusStandardData)row).Count };

    // matrix[taxon][index].upper(): a Seq gives a letter, a StandardData row a dict (which has no upper())
    private static string UpperLetter(object row, long index)
    {
        long length = RowLength(row);
        long i = index < 0 ? index + length : index;
        if (i < 0 || i >= length)
            throw new PythonIndexErrorException(row is string ? "index out of range" : "list index out of range");
        if (row is not string text)
            throw new PythonAttributeErrorException("'dict' object has no attribute 'upper'");
        return PythonText.Upper(text[(int)i].ToString());
    }

    private string GapMode()
    {
        if (!_options.TryGetValue("gapmode", out var mode))
            throw new PythonKeyErrorException("'gapmode'");
        return mode is null ? throw new PythonAttributeErrorException("'NoneType' object has no attribute 'lower'") : PythonText.Lower(mode);
    }

    private PyDict<string, string> Ambiguous() => _hasAmbiguousValues ? _ambiguousValues : throw new PythonAttributeErrorException(NoAmbiguousValues);

    /// <summary><c>nexus.constant(matrix, delete, exclude)</c>: the positions of the characters that are constant in all (not deleted) taxa, ambiguity codes expanded; null when every taxon is deleted.</summary>
    /// <param name="matrix">The matrix to look at (<c>None</c> or an empty one: the matrix of the object).</param>
    /// <param name="delete">The taxa to leave out.</param>
    /// <param name="exclude">The positions to leave out.</param>
    /// <exception cref="PythonAttributeErrorException">No <c>format</c> command was read (<c>ambiguous_values</c>), or a <c>standard</c> row is indexed.</exception>
    /// <exception cref="PythonIndexErrorException">A row is shorter than the first one.</exception>
    public IReadOnlyList<long>? Constant(NexusMatrix? matrix = null, IReadOnlyList<string>? delete = null, IReadOnlyList<long>? exclude = null)
    {
        var m = PickMatrix(matrix);
        delete ??= [];
        exclude ??= [];
        var undelete = new List<string>();
        foreach (string t in _taxLabels)
        {
            if (InMatrix(m, t) && !delete.Contains(t))
                undelete.Add(t);
        }

        if (undelete.Count == 0)
            return null;
        if (undelete.Count == 1)
            return [.. Enumerable.Range(0, RowLength(m![undelete[0]])).Select(x => (long)x).Where(x => !exclude.Contains(x))];
        var constant = new List<(long Position, string States)>();
        string first = m![undelete[0]].ToString()!;
        for (int x = 0; x < first.Length; x++)
        {
            if (exclude.Contains(x))
                continue;
            string n = PythonText.Upper(first[x].ToString());
            constant.Add((x, Ambiguous().TryGetValue(n, out var expanded) ? expanded : n));
        }

        foreach (string taxon in undelete.Skip(1))
        {
            var next = new List<(long Position, string States)>();
            foreach (var site in constant)
            {
                string seqsite = UpperLetter(m[taxon], site.Position);
                if (seqsite == Missing || (seqsite == Gap && GapMode() == "missing") || seqsite == site.States)
                {
                    next.Add(site);
                }
                else if (site.States.Contains(seqsite, StringComparison.Ordinal) || site.States == Missing || (GapMode() == "missing" && site.States == Gap))
                {
                    next.Add((site.Position, Ambiguous().TryGetValue(seqsite, out var subset) ? subset : seqsite));
                }
                else if (Ambiguous().TryGetValue(seqsite, out var codes))
                {
                    var intersection = new List<char>();
                    foreach (char c in codes.Distinct())
                    {
                        if (site.States.Contains(c, StringComparison.Ordinal))
                            intersection.Add(c);
                    }

                    if (intersection.Count > 0)
                        next.Add((site.Position, new string([.. intersection])));
                }
            }

            constant = next;
        }

        return [.. constant.Select(s => s.Position)];
    }

    /// <summary><c>nexus.cstatus(site, delete, narrow)</c>: the sorted states of one character over the (not deleted) taxa; <paramref name="narrow"/> is the PAUP mode (<c>a c ?</c> gives <c>a c</c>, <c>? ? ?</c> gives <c>?</c>).</summary>
    /// <param name="site">The position (negative counts from the end, as a Python index).</param>
    /// <param name="delete">The taxa to leave out.</param>
    /// <param name="narrow">PAUP mode.</param>
    /// <returns>The states, or null when every taxon is deleted.</returns>
    /// <exception cref="PythonKeyErrorException">A letter has no ambiguity entry (the repr of the letter), or a taxon is not in the matrix.</exception>
    public IReadOnlyList<string>? CStatus(long site, IReadOnlyList<string>? delete = null, bool narrow = true)
    {
        delete ??= [];
        var undelete = _taxLabels.Where(t => !delete.Contains(t)).ToList();
        if (undelete.Count == 0)
            return null;
        var status = new List<string>();
        foreach (string t in undelete)
        {
            if (_matrix is null)
                throw new PythonTypeErrorException("'NoneType' object is not subscriptable");
            if (!_matrix.TryGetValue(t, out var row))
                throw new PythonKeyErrorException(PythonText.ReprString(t));
            string c = UpperLetter(row, site);
            if (_options.TryGetValue("gapmode", out var mode) && mode == "missing" && c == Gap)
                c = Missing;
            if (narrow && c == Missing)
            {
                if (!status.Contains(c))
                    status.Add(c);
            }
            else
            {
                if (!Ambiguous().TryGetValue(c, out var states))
                    throw new PythonKeyErrorException(PythonText.ReprString(c));
                foreach (string b in PythonText.Characters(states))
                {
                    if (!status.Contains(b))
                        status.Add(b);
                }
            }
        }

        if (status.Contains(Missing) && narrow && status.Count > 1)
            status = [.. status.Where(s => s != Missing)];
        status.Sort(PythonText.CompareCodePoints);
        return status;
    }

    /// <summary><c>nexus.weighted_stepmatrix(name, exclude, delete)</c>: the PAUP <c>usertype</c> step matrix of the character states (Wheeler 1990): associations of the states per character, normalised, negative logarithm.</summary>
    /// <param name="name">The name of the matrix.</param>
    /// <param name="exclude">The positions to leave out.</param>
    /// <param name="delete">The taxa to leave out.</param>
    /// <exception cref="PythonKeyErrorException">A pair of states is not in the step matrix.</exception>
    /// <exception cref="PythonTypeErrorException">Every taxon is deleted (<c>'NoneType' object is not subscriptable</c>).</exception>
    public string WeightedStepMatrix(string name = "your_name_here", IReadOnlyList<long>? exclude = null, IReadOnlyList<string>? delete = null)
    {
        exclude ??= [];
        if (!_hasAmbiguousValues)
            throw new PythonAttributeErrorException("'Nexus' object has no attribute 'unambiguous_letters'");
        var m = new NexusStepMatrix(_unambiguousLetters, Gap);
        for (long site = 0; site < (long)Nchar; site++)
        {
            if (exclude.Contains(site))
                continue;
            var status = CStatus(site, delete) ?? throw new PythonTypeErrorException("'NoneType' object is not subscriptable");
            for (int i = 0; i < status.Count - 1; i++)
            {
                for (int j = i + 1; j < status.Count; j++)
                    m.Add(PythonText.Upper(status[i]), PythonText.Upper(status[j]), 1);
            }
        }

        m.Transformation();
        m.Weighting();
        return m.Print(name);
    }

    /// <summary><c>nexus.crop_matrix(matrix, delete, exclude)</c>: the matrix without the deleted taxa and the excluded characters. With <paramref name="exclude"/> null (Python's default, the tuple <c>()</c>) or not empty the rows are rebuilt as <c>Seq</c>;
    /// with an empty list (<c>[]</c>) the rows are the original objects.</summary>
    /// <param name="matrix">The matrix to crop (<c>None</c> or an empty one: the matrix of the object).</param>
    /// <param name="delete">The taxa to leave out.</param>
    /// <param name="exclude">The positions to leave out.</param>
    /// <exception cref="NexusException">An unknown taxon in <paramref name="delete"/>.</exception>
    public NexusMatrix CropMatrix(NexusMatrix? matrix = null, IReadOnlyList<string>? delete = null, IReadOnlyList<long>? exclude = null)
    {
        var m = PickMatrix(matrix);
        delete ??= [];
        if (delete.Any(t => CheckTaxLabels(t) is not { Length: > 0 }))
            throw new NexusException($"Unknown taxa: {string.Join(", ", delete.Distinct().Except(_taxLabels))}");
        var result = new PyDict<string, object>();
        var undelete = new List<string>();
        foreach (string t in _taxLabels)
        {
            if (InMatrix(m, t) && !delete.Contains(t))
                undelete.Add(t);
        }

        if (exclude is { Count: 0 })
        {
            foreach (string t in undelete)
                result[t] = m![t];
            return new NexusMatrix(result);
        }

        if (undelete.Count == 0)
            return new NexusMatrix(result);
        var rows = undelete.Select(k => m![k].ToString()!).ToList();
        int columns = rows.Min(r => r.Length);
        var kept = Enumerable.Range(0, columns).Where(i => exclude is null || !exclude.Contains(i)).ToList();
        for (int k = 0; k < undelete.Count; k++)
            result[undelete[k]] = new string([.. kept.Select(i => rows[k][i])]);
        return new NexusMatrix(result);
    }

    /// <summary><c>nexus.bootstrap(matrix, delete, exclude)</c>: the matrix with its characters resampled with replacement (<c>random.randint</c> for every drawn character).</summary>
    /// <param name="random">The generator the draws come from (Python's module-level <c>random</c>).</param>
    /// <param name="matrix">The matrix (<c>None</c> or an empty one: the matrix of the object); only the type of its first row is looked at.</param>
    /// <param name="delete">The taxa to leave out.</param>
    /// <param name="exclude">The positions to leave out.</param>
    /// <exception cref="PythonTypeErrorException">A <c>standard</c> row that is resampled as it is (<c>sequence item 0: expected str instance, dict found</c>).</exception>
    public NexusMatrix Bootstrap(PythonRandom random, NexusMatrix? matrix = null, IReadOnlyList<string>? delete = null, IReadOnlyList<long>? exclude = null)
    {
        ArgumentNullException.ThrowIfNull(random);
        var m = PickMatrix(matrix);
        if (m is null)
            throw new PythonAttributeErrorException("'NoneType' object has no attribute 'keys'");
        if (m.Count == 0)
            throw new PythonIndexErrorException("list index out of range");
        bool seqObjects = m[m.Keys[0]] is string;
        var cm = CropMatrix(null, delete, exclude);
        if (cm.Count == 0)
            return new NexusMatrix(new PyDict<string, object>());
        if (RowLength(cm.Rows[cm.Rows.Keys[0]]) == 0)
            return cm;
        var undelete = _taxLabels.Where(t => cm.Rows.ContainsKey(t)).ToList();
        if (!seqObjects && undelete.Any(t => cm.Rows[t] is NexusStandardData))
            throw new PythonTypeErrorException("sequence item 0: expected str instance, dict found");
        var rows = undelete.Select(t => cm.Rows[t].ToString()!).ToList();
        int sites = rows.Min(r => r.Length);
        var drawn = new int[sites];
        for (int i = 0; i < sites; i++)
            drawn[i] = (int)random.RandInt(0, sites - 1);
        var result = new PyDict<string, object>();
        for (int k = 0; k < undelete.Count; k++)
        {
            var text = new StringBuilder(sites);
            foreach (int site in drawn)
                text.Append(rows[k][site]);
            result[undelete[k]] = seqObjects ? text.ToString() : new PythonStr(text.ToString());
        }

        return new NexusMatrix(result);
    }

    // ------------------------------------------------------------- export ----

    private static readonly string[] NexusExtensions = ["paup", "nexus", "nex", "dat"];

    private string ExportName(string? filename, string suffix)
    {
        if (!string.IsNullOrEmpty(filename))
            return filename;
        if (Filename.Contains('.', StringComparison.Ordinal) && NexusExtensions.Contains(PythonText.Lower(Filename.Split('.')[^1])))
            return string.Join('.', Filename.Split('.')[..^1]) + suffix;
        return Filename + suffix;
    }

    /// <summary><c>nexus.export_phylip(filename)</c> as text: the name the file gets (the given one, else <c>Filename</c> with its NEXUS extension replaced by <c>.phy</c>) and the relaxed PHYLIP text (names not truncated, not checked).</summary>
    /// <param name="filename">The file name (null or empty: derived).</param>
    /// <exception cref="PythonTypeErrorException">There is no matrix.</exception>
    /// <exception cref="PythonKeyErrorException">A taxon label is not in the matrix.</exception>
    public (string FileName, string Text) ExportPhylipText(string? filename = null)
    {
        string name = ExportName(filename, ".phy");
        var text = new StringBuilder();
        text.Append(Ntax.ToString(CultureInfo.InvariantCulture)).Append(' ').Append(Nchar.ToString(CultureInfo.InvariantCulture)).Append('\n');
        foreach (string taxon in _taxLabels)
            text.Append(SafeName(taxon)).Append(' ').Append(Row(taxon)).Append('\n');
        return (name, text.ToString());
    }

    /// <summary><c>nexus.export_fasta(filename, width)</c> as text: the name the file gets and the FASTA text (the sequence cut into lines of <paramref name="width"/>).</summary>
    /// <param name="filename">The file name (null or empty: derived, with <c>.fas</c>).</param>
    /// <param name="width">The line width (0 is Python's <c>ValueError</c> of <c>range()</c>; a negative one writes no sequence lines).</param>
    public (string FileName, string Text) ExportFastaText(string? filename = null, int width = 70)
    {
        string name = ExportName(filename, ".fas");
        var text = new StringBuilder();
        foreach (string taxon in _taxLabels)
        {
            text.Append('>').Append(SafeName(taxon)).Append('\n');
            string row = Row(taxon);
            if (width == 0)
                throw new PythonValueErrorException("range() arg 3 must not be zero");
            for (int i = 0; width > 0 && i < row.Length; i += width)
                text.Append(row.AsSpan(i, Math.Min(width, row.Length - i))).Append('\n');
        }

        return (name, text.ToString());
    }

    /// <summary><c>nexus.export_phylip(filename)</c>: writes the file (relative names under <paramref name="directory"/>, else the current directory) and returns its name.</summary>
    /// <param name="filename">The file name (null or empty: derived).</param>
    /// <param name="directory">The directory relative names are resolved against (null: the current directory).</param>
    /// <exception cref="DirectoryNotFoundException">The directory part of the name does not exist (Python's <c>FileNotFoundError</c>, with its message).</exception>
    public string ExportPhylip(string? filename = null, string? directory = null)
    {
        string name = ExportName(filename, ".phy");
        OpenCheck(name, directory);
        var (_, text) = ExportPhylipText(filename);
        File.WriteAllText(Path.Combine(directory ?? "", name), text, new UTF8Encoding(false));
        return name;
    }

    /// <summary><c>nexus.export_fasta(filename, width)</c>: writes the file and returns its name (see <see cref="ExportPhylip"/>).</summary>
    /// <param name="filename">The file name (null or empty: derived).</param>
    /// <param name="width">The line width.</param>
    /// <param name="directory">The directory relative names are resolved against.</param>
    public string ExportFasta(string? filename = null, int width = 70, string? directory = null)
    {
        string name = ExportName(filename, ".fas");
        OpenCheck(name, directory);
        var (_, text) = ExportFastaText(filename, width);
        File.WriteAllText(Path.Combine(directory ?? "", name), text, new UTF8Encoding(false));
        return name;
    }

    private static void OpenCheck(string name, string? directory)
    {
        string? parent = Path.GetDirectoryName(Path.Combine(directory ?? "", name));
        if (!string.IsNullOrEmpty(parent) && !Directory.Exists(parent))
            throw new DirectoryNotFoundException($"[Errno 2] No such file or directory: {PythonText.ReprString(name)}");
    }

    private string Row(string taxon)
    {
        if (_matrix is null)
            throw new PythonTypeErrorException("'NoneType' object is not subscriptable");
        return _matrix.TryGetValue(taxon, out var row) ? row.ToString()! : throw new PythonKeyErrorException(PythonText.ReprString(taxon));
    }

    // ------------------------------------------------------------- combine ----

    private static string PyReplace(string text, string old, string replacement)
    {
        if (old.Length > 0)
            return text.Replace(old, replacement, StringComparison.Ordinal);
        var sb = new StringBuilder(replacement);
        foreach (char c in text)
            sb.Append(c).Append(replacement);
        return sb.ToString();
    }

    // copy.deepcopy(self): the trees and blocks are not changed by any helper, they are shared
    private BioNexus DeepCopy()
    {
        var copy = (BioNexus)MemberwiseClone();
        copy._unalteredTaxLabels = [.. _unalteredTaxLabels];
        copy._taxLabels = [.. _taxLabels];
        copy._charLabels = _charLabels?.Clone();
        copy._stateLabels = _stateLabels?.Clone(v => [.. v]);
        copy._matrix = _matrix?.Clone();
        copy._unknownBlocks = [.. _unknownBlocks];
        copy._taxSets = _taxSets.Clone(v => [.. v]);
        copy._charSets = _charSets.Clone(v => [.. v]);
        copy._charPartitions = _charPartitions.Clone(p => p.Clone(v => [.. v]));
        copy._taxPartitions = _taxPartitions.Clone(p => p.Clone(v => [.. v]));
        copy._trees = [.. _trees];
        copy._translate = _translate?.Clone();
        copy._structured = [.. _structured];
        copy._set = _set.Clone();
        copy._options = _options.Clone();
        copy._eliminate = _eliminate?.Clone();
        copy._ambiguousValues = _ambiguousValues.Clone();
        copy._revAmbiguousValues = _revAmbiguousValues is null ? null : new Dictionary<string, string>(_revAmbiguousValues);
        return copy;
    }

    /// <summary><c>Nexus.combine(matrices)</c>: the matrices (name, object) joined into a new object: taxa that are missing from a matrix get the missing symbol, character sets / taxon sets / character labels are prefixed and shifted, one partition <c>combined</c>
    /// holds the matrices, and every matrix becomes a character set. Biopython 1.88 renames the sets of the first matrix with <c>for cn, cs in d.items(): d[new] = cs; del d[cn]</c>, which stops with <c>RuntimeError</c> as soon as that matrix has a character set or taxon set.</summary>
    /// <param name="matrices">The name and object of every matrix.</param>
    /// <returns>The combined object, or null for an empty list.</returns>
    /// <exception cref="PythonRuntimeErrorException">The first matrix has character sets or taxon sets (the message is the one the dictionary iterator of CPython 3.13 gives).</exception>
    public static BioNexus? Combine(IReadOnlyList<KeyValuePair<string, BioNexus>> matrices)
    {
        ArgumentNullException.ThrowIfNull(matrices);
        if (matrices.Count == 0)
            return null;
        string name = matrices[0].Key;
        var combined = matrices[0].Value.DeepCopy();
        if (matrices.Select(n => n.Value.DataType).Distinct().Count() > 1)
            combined.DataType = "None";
        combined._charLabels = null;
        combined._stateLabels = null;
        combined.Interleave = false;
        combined._translate = null;
        foreach (var keys in new[] { combined._charSets.Keys, combined._taxSets.Keys })
        {
            if (PythonDictIteration.RenameWithPrefix(keys, name).Error is { } error)
                throw new PythonRuntimeErrorException(error);
        }

        var partition = new PyDict<string, List<long>>();
        partition[name] = [.. Enumerable.Range(0, (int)combined.Nchar).Select(i => (long)i)];
        combined._charPartitions = new PyDict<string, PyDict<string, List<long>>>();
        combined._charPartitions["combined"] = partition;
        foreach (var (n, m) in matrices.Skip(1))
        {
            var both = combined._taxLabels.Where(t => m._taxLabels.Contains(t)).ToList();
            var combinedOnly = combined._taxLabels.Where(t => !both.Contains(t)).ToList();
            var mOnly = m._taxLabels.Where(t => !both.Contains(t)).ToList();
            foreach (string t in both)
                combined.AppendToRow(t, Unify(m, m.Row(t), combined));
            foreach (string t in combinedOnly)
                combined.AppendToRow(t, string.Concat(Enumerable.Repeat(combined.Missing, (int)m.Nchar)));
            foreach (string t in mOnly)
                combined._matrix![t] = string.Concat(Enumerable.Repeat(combined.Missing, (int)combined.Nchar)) + Unify(m, m.Row(t), combined);
            combined._taxLabels.AddRange(mOnly);
            foreach (var kv in m._charSets.Items)
                combined._charSets[$"{n}.{kv.Key}"] = [.. kv.Value.Select(x => x + (long)combined.Nchar)];
            if (m._taxSets.Count > 0)
            {
                foreach (var kv in m._taxSets.Items)
                    combined._taxSets[$"{n}.{kv.Key}"] = kv.Value;
            }

            combined._charPartitions["combined"][n] = [.. Enumerable.Range((int)combined.Nchar, (int)m.Nchar).Select(i => (long)i)];
            if (m._charLabels is { Count: > 0 })
            {
                combined._charLabels ??= new PyDict<long, string?>();
                foreach (var kv in m._charLabels.Items)
                    combined._charLabels[(long)combined.Nchar + kv.Key] = kv.Value;
            }

            combined.Nchar += m.Nchar;
            combined.Ntax += mOnly.Count;
        }

        foreach (string c in combined._charPartitions["combined"].Keys)
            combined._charSets[c] = combined._charPartitions["combined"][c];
        return combined;
    }

    private static string Unify(BioNexus from, string text, BioNexus to) => PyReplace(PyReplace(text, from.Gap, to.Gap), from.Missing, to.Missing);

    // matrix[t] += Seq(...): a StandardData row has no __add__ (Seq.__radd__ does not take it either)
    private void AppendToRow(string taxon, string text)
    {
        if (_matrix![taxon] is NexusStandardData)
            throw new PythonTypeErrorException("unsupported operand type(s) for +=: 'StandardData' and 'Seq'");
        _matrix[taxon] = (string)_matrix[taxon] + text;
    }
}
