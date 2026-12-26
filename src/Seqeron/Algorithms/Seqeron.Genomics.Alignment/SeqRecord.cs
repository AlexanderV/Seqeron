using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// <c>Bio.SeqRecord.SeqRecord</c> of Biopython 1.88 as the rows of a <see cref="MultipleSeqAlignment"/> use it (B09 WP67, F307, R14-10b): the sequence text with identifier, name, description, annotations, per-letter annotations (a string or an
/// array of one entry per letter; the restricted dictionary of Biopython: any other value or a length that differs from the sequence is refused) and database cross-references. Slicing keeps id / name / description and <c>molecule_type</c>, slices the
/// letter annotations and keeps the <see cref="SeqFeature"/>s that lie fully inside the slice (shifted; none with a step other than 1); adding two records merges them as <c>SeqRecord.__add__</c> does (the features of the right record are shifted by the length of the left).
/// </summary>
public sealed class SeqRecord
{
    /// <summary>The identifier of a record without one (<c>"&lt;unknown id&gt;"</c>).</summary>
    public const string UnknownId = "<unknown id>";

    /// <summary>The name of a record without one.</summary>
    public const string UnknownName = "<unknown name>";

    /// <summary>The description of a record without one.</summary>
    public const string UnknownDescription = "<unknown description>";

    private readonly JsonObject _letterAnnotations = [];
    private readonly List<SeqFeature> _features = [];
    private readonly SeqContent _content;

    /// <summary>Creates a record.</summary>
    /// <param name="seq">The sequence text (<c>record.seq</c>).</param>
    /// <param name="id">The identifier (default <c>&lt;unknown id&gt;</c>).</param>
    /// <param name="name">The name (default <c>&lt;unknown name&gt;</c>).</param>
    /// <param name="description">The description (default <c>&lt;unknown description&gt;</c>).</param>
    /// <param name="annotations"><c>record.annotations</c>.</param>
    /// <param name="letterAnnotations"><c>record.letter_annotations</c>: strings or arrays with one entry per letter.</param>
    /// <param name="dbxrefs"><c>record.dbxrefs</c>.</param>
    /// <param name="features"><c>record.features</c>.</param>
    /// <param name="undefinedLength"><c>Seq(None, length=n)</c>: when given and not zero, the length of the sequence is known and its letters are not (<paramref name="seq"/> must be empty; zero is the empty sequence; <see cref="Seq"/> then throws <see cref="PythonUndefinedSequenceErrorException"/> like <c>str(record.seq)</c>).</param>
    /// <exception cref="ArgumentException">A letter annotation is not a string or an array of the length of the sequence (Biopython's <c>TypeError</c>).</exception>
    public SeqRecord(string seq, string? id = null, string? name = null, string? description = null, JsonObject? annotations = null, JsonObject? letterAnnotations = null, IEnumerable<string>? dbxrefs = null, IEnumerable<SeqFeature>? features = null, long? undefinedLength = null)
        : this(ContentOf(seq, undefinedLength), id, name, description, annotations, letterAnnotations, dbxrefs, features)
    {
    }

    /// <summary>Creates a record whose sequence is a <see cref="SeqContent"/> (defined, <c>Seq(None, length=n)</c> or partially defined).</summary>
    /// <param name="content">The sequence (<c>record.seq</c>).</param>
    /// <param name="id">The identifier (default <c>&lt;unknown id&gt;</c>).</param>
    /// <param name="name">The name (default <c>&lt;unknown name&gt;</c>).</param>
    /// <param name="description">The description (default <c>&lt;unknown description&gt;</c>).</param>
    /// <param name="annotations"><c>record.annotations</c>.</param>
    /// <param name="letterAnnotations"><c>record.letter_annotations</c>.</param>
    /// <param name="dbxrefs"><c>record.dbxrefs</c>.</param>
    /// <param name="features"><c>record.features</c>.</param>
    /// <exception cref="ArgumentException">A letter annotation is not a string or an array of the length of the sequence (Biopython's <c>TypeError</c>).</exception>
    public SeqRecord(SeqContent content, string? id = null, string? name = null, string? description = null, JsonObject? annotations = null, JsonObject? letterAnnotations = null, IEnumerable<string>? dbxrefs = null, IEnumerable<SeqFeature>? features = null)
    {
        _content = content ?? throw new ArgumentNullException(nameof(content));
        Id = id ?? UnknownId;
        Name = name ?? UnknownName;
        Description = description ?? UnknownDescription;
        Annotations = annotations is null ? [] : (JsonObject)annotations.DeepClone();
        DbXrefs = dbxrefs is null ? [] : [.. dbxrefs];
        if (features is not null)
            _features.AddRange(features);
        if (letterAnnotations is not null)
        {
            // the property setter of Biopython: every entry must have the length of the sequence, the message lists the entries that do not
            var wrong = letterAnnotations.Where(kv => !IsSequenceOfLength(kv.Value, Length)).ToList();
            if (wrong.Count > 0)
                throw new ArgumentException("The per-letter-annotations have the same length as the sequence, but found: \n " + string.Join(",", wrong.Select(kv => $"{kv.Key}={PythonText.Str(kv.Value)}")));
            foreach (var kv in letterAnnotations)
                _letterAnnotations[kv.Key] = kv.Value?.DeepClone();
        }
    }

    private static SeqContent ContentOf(string seq, long? undefinedLength)
    {
        ArgumentNullException.ThrowIfNull(seq);
        if (undefinedLength is < 0)
            throw new ArgumentOutOfRangeException(nameof(undefinedLength), "The length of an undefined sequence is not negative.");
        if (undefinedLength is not null && seq.Length > 0)
            throw new ArgumentException("An undefined sequence has no letters.", nameof(seq));
        return undefinedLength is { } n ? SeqContent.Undefined(n) : SeqContent.Defined(seq);     // Seq(None, length=0) is the empty sequence (Bio.Seq: "if length == 0: data = b''")
    }

    /// <summary>The sequence with its three states (<c>record.seq</c>): defined, <c>Seq(None, length=n)</c> or partially defined.</summary>
    public SeqContent Content => _content;

    /// <summary>The sequence (<c>str(record.seq)</c>).</summary>
    /// <exception cref="PythonUndefinedSequenceErrorException">The letters are not (all) defined (<see cref="Content"/>).</exception>
    public string Seq => _content.Text;

    /// <summary><c>Seq(None, length=n)</c>: the length of a sequence whose letters are all undefined (null for a defined or partially defined sequence).</summary>
    public long? UndefinedLength => _content.Kind == SeqContentKind.Undefined ? _content.Length : null;

    /// <summary><c>len(record)</c> (a sequence longer than <see cref="int.MaxValue"/> reports <see cref="int.MaxValue"/>; <see cref="LongLength"/> is exact).</summary>
    public int Length => (int)Math.Min(_content.Length, int.MaxValue);

    /// <summary><c>len(record)</c> without the limit of <see cref="Length"/>.</summary>
    public long LongLength => _content.Length;

    /// <summary><c>record.id</c>.</summary>
    public string Id { get; set; }

    /// <summary><c>record.name</c>.</summary>
    public string Name { get; set; }

    /// <summary><c>record.description</c>.</summary>
    public string Description { get; set; }

    /// <summary><c>record.annotations</c>.</summary>
    public JsonObject Annotations { get; }

    /// <summary><c>record.dbxrefs</c>.</summary>
    public List<string> DbXrefs { get; }

    /// <summary><c>record.features</c> (a list: append, remove, insert as in Python).</summary>
    public List<SeqFeature> Features => _features;

    /// <summary><c>record.letter_annotations</c> (read; set entries with <see cref="SetLetterAnnotation"/>).</summary>
    public JsonObject LetterAnnotations => _letterAnnotations;

    /// <summary><c>record.letter_annotations[key] = value</c> of the restricted dictionary.</summary>
    /// <exception cref="ArgumentException">The value is not a string or an array of the length of the sequence.</exception>
    public void SetLetterAnnotation(string key, JsonNode? value)
    {
        if (!IsSequenceOfLength(value, Length))
            throw new ArgumentException($"Any per-letter annotation should be a Python sequence (list, tuple or string) of the same length as the biological sequence, here {Length}.");
        _letterAnnotations[key] = value!.DeepClone();
    }

    internal static bool IsSequenceOfLength(JsonNode? value, int length) => value switch
    {
        JsonArray a => a.Count == length,
        JsonValue v when v.TryGetValue<string>(out var s) => PythonText.Length(s) == length,
        _ => false,
    };

    /// <summary><c>record[i]</c>: one letter (negative indices count from the end).</summary>
    /// <exception cref="PythonIndexErrorException">Python's <c>IndexError: index out of range</c>.</exception>
    /// <exception cref="PythonUndefinedSequenceErrorException">The letter is not defined.</exception>
    public string this[int index]
    {
        get
        {
            return _content.At(index);
        }
    }

    /// <summary><c>record[start:stop:step]</c>: the sliced letters with id, name, description, <c>molecule_type</c>, the sliced letter annotations and (step 1) the features that lie fully inside the slice, shifted by <c>-start</c>. A feature that references another sequence (its
    /// location has a <c>ref</c> / <c>ref_db</c>) is skipped (Biopython warns), a feature whose positions cannot be compared (an unknown position) is skipped.</summary>
    /// <exception cref="PythonAttributeErrorException">A feature without a location (Python's <c>AttributeError</c>).</exception>
    public SeqRecord Slice(PySlice slice)
    {
        var (start, stop, step) = slice.Indices(Length);
        var answer = new SeqRecord(_content.Slice(slice), Id, Name, Description);
        if (Annotations.TryGetPropertyValue("molecule_type", out var molecule))
            answer.Annotations["molecule_type"] = molecule?.DeepClone();
        if (step == 1)
        {
            foreach (var f in _features)
            {
                var location = f.Location ?? throw new PythonAttributeErrorException("'NoneType' object has no attribute 'ref'");
                if (!string.IsNullOrEmpty(location.Ref) || !string.IsNullOrEmpty(location.RefDb))
                    continue;
                try
                {
                    if (start <= location.Start.Number && location.End.Number <= stop)
                        answer._features.Add(f.Shift(-start));
                }
                catch (PythonTypeErrorException)
                {
                    // Python: except TypeError: pass (an unknown position cannot be compared)
                }
            }
        }

        if (_letterAnnotations.Count > 0)
        {
            var indices = slice.Range(Length);
            foreach (var kv in _letterAnnotations)
                answer._letterAnnotations[kv.Key] = Pick(kv.Value!, indices);
        }

        return answer;
    }

    internal static JsonNode Pick(JsonNode value, IReadOnlyList<int> indices)
    {
        if (value is JsonArray array)
            return new JsonArray([.. indices.Select(i => array[i]?.DeepClone())]);
        var chars = PythonText.Characters(value.GetValue<string>()).ToArray();
        return JsonValue.Create(string.Concat(indices.Select(i => chars[i])))!;
    }

    /// <summary><c>record + other</c> (<c>SeqRecord.__add__</c> of two records): the sequences are joined; id, name, description and every annotation the two have in common are kept, the cross-references are united,
    /// letter annotations present in both are concatenated.</summary>
    /// <exception cref="PythonTypeErrorException">A letter annotation is a string in one record and an array in the other (Python's <c>TypeError</c>).</exception>
    public SeqRecord Add(SeqRecord other)
    {
        ArgumentNullException.ThrowIfNull(other);
        var answer = new SeqRecord(_content.Add(other._content), dbxrefs: DbXrefs, features: _features);
        foreach (var f in other._features)
            answer._features.Add(f.Shift(Length));
        foreach (var r in other.DbXrefs)
            if (!answer.DbXrefs.Contains(r))
                answer.DbXrefs.Add(r);
        if (Id == other.Id)
            answer.Id = Id;
        if (Name == other.Name)
            answer.Name = Name;
        if (Description == other.Description)
            answer.Description = Description;
        foreach (var kv in Annotations)
            if (other.Annotations.TryGetPropertyValue(kv.Key, out var v) && JsonNode.DeepEquals(v, kv.Value))
                answer.Annotations[kv.Key] = kv.Value?.DeepClone();
        foreach (var kv in _letterAnnotations)
            if (other._letterAnnotations.TryGetPropertyValue(kv.Key, out var v))
                answer._letterAnnotations[kv.Key] = Concatenate(kv.Value!, v!);
        return answer;
    }

    /// <summary><c>record + text</c> (a plain string or Seq on the right): the letters are appended; id, name, description, annotations, cross-references and features are copied, the letter annotations are lost.</summary>
    public SeqRecord Add(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return Add(SeqContent.Defined(text));
    }

    /// <summary><c>record + seq</c> (a <c>Seq</c> on the right, which may be undefined or partially defined): see <see cref="Add(string)"/>.</summary>
    public SeqRecord Add(SeqContent seq)
    {
        ArgumentNullException.ThrowIfNull(seq);
        return new SeqRecord(_content.Add(seq), Id, Name, Description, Annotations, null, DbXrefs, _features);
    }

    /// <summary><c>text + record</c> (<c>SeqRecord.__radd__</c>): the letters are put in front and the features shifted by the length of the text; the letter annotations are lost.</summary>
    public SeqRecord AddLeft(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return AddLeft(SeqContent.Defined(text));
    }

    /// <summary><c>seq + record</c> (a <c>Seq</c> on the left, which may be undefined or partially defined): see <see cref="AddLeft(string)"/>.</summary>
    public SeqRecord AddLeft(SeqContent seq)
    {
        ArgumentNullException.ThrowIfNull(seq);
        return new SeqRecord(seq.Add(_content), Id, Name, Description, Annotations, null, DbXrefs, _features.Select(f => f.Shift(seq.Length)));
    }

    // Python's v + w of two strings or two lists
    internal static JsonNode Concatenate(JsonNode a, JsonNode b)
    {
        if (a is JsonArray x && b is JsonArray y)
            return new JsonArray([.. x.Select(n => n?.DeepClone()), .. y.Select(n => n?.DeepClone())]);
        if (a is JsonValue && b is JsonValue && a.GetValueKind() == System.Text.Json.JsonValueKind.String && b.GetValueKind() == System.Text.Json.JsonValueKind.String)
            return JsonValue.Create(a.GetValue<string>() + b.GetValue<string>())!;
        throw new PythonTypeErrorException(a is JsonArray ? "can only concatenate list (not \"str\") to list" : "can only concatenate str (not \"list\") to str");
    }

    /// <summary>The record as text of one line (<c>"&lt;seq&gt; &lt;id&gt;"</c>, the sequence cut to 44 letters, <c>...</c> and the last 3 above 50).</summary>
    internal string ToRowText(int length = 50)
    {
        int n = Length;
        return n <= length ? $"{Seq} {Id}" : $"{PythonText.Truncate(Seq, length - 6)}...{PythonText.Slice(Seq, n - 3, n)} {Id}";
    }
}
