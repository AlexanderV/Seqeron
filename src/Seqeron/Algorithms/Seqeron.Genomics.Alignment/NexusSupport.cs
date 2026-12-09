using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>StopIteration</c> escaping from a <c>next()</c> that has no handler (the NEXUS matrix parser of Biopython 1.88 runs out of lines inside a row).</summary>
public sealed class PythonStopIterationException() : InvalidOperationException("");

/// <summary>A call of the reference that never returns (it loops for ever or until the memory is gone); the exception stands for the bounded-resource form of the oracle (a run is cut off after 0.6 s or 3 GiB).</summary>
public sealed class PythonNonTerminationException(string message) : InvalidOperationException(message);

/// <summary>Python's <c>IndexError</c> of a list, string or sequence index outside its range.</summary>
public sealed class PythonIndexErrorException(string message) : InvalidOperationException(message);

/// <summary>Python's <c>AttributeError</c> (the NEXUS reader of Biopython 1.88 reports it as <c>Unknown command</c>).</summary>
public sealed class PythonAttributeErrorException(string message = "AttributeError") : InvalidOperationException(message);

/// <summary>An insertion-ordered dictionary (Python <c>dict</c>: re-assigning a key keeps its place).</summary>
internal sealed class PyDict<TKey, TValue> where TKey : notnull
{
    private readonly List<TKey> _keys = [];
    private readonly Dictionary<TKey, TValue> _map = [];

    internal int Count => _keys.Count;

    internal IReadOnlyList<TKey> Keys => _keys;

    internal IEnumerable<KeyValuePair<TKey, TValue>> Items => _keys.Select(k => new KeyValuePair<TKey, TValue>(k, _map[k]));

    internal TValue this[TKey key]
    {
        get => _map[key];
        set
        {
            if (!_map.ContainsKey(key))
                _keys.Add(key);
            _map[key] = value;
        }
    }

    /// <summary><c>copy.deepcopy(d)</c> of a dictionary: a new dictionary with the same insertion order; <paramref name="copyValue"/> copies a mutable value.</summary>
    internal PyDict<TKey, TValue> Clone(Func<TValue, TValue>? copyValue = null)
    {
        var copy = new PyDict<TKey, TValue>();
        foreach (var kv in Items)
            copy[kv.Key] = copyValue is null ? kv.Value : copyValue(kv.Value);
        return copy;
    }

    internal bool ContainsKey(TKey key) => _map.ContainsKey(key);

    internal bool TryGetValue(TKey key, out TValue value) => _map.TryGetValue(key, out value!);

    internal IEnumerable<TValue> Values => _keys.Select(k => _map[k]);
}

/// <summary>What <c>Nexus._parse_list</c> asks of a <c>CharBuffer</c>: the next word and a look at the next non-white-space item.</summary>
internal interface INexusWordSource
{
    string? PeekNonWhitespaceItem();

    string? NextNonWhitespaceItem();

    string? NextWord();
}

/// <summary><c>CharBuffer(items)</c> of a list of strings (<c>list(dict)</c>: the keys of an option dictionary): the items are the "characters", a multi-character item takes part in the tests <c>c in PUNCTUATION</c> / <c>c in WHITESPACE</c> as a substring.</summary>
internal sealed class NexusItemBuffer(IEnumerable<string> items) : INexusWordSource
{
    private const string Punctuation = "()[]{}\\,;:=*\\'\"`+-<>";
    private const string Whitespace = " \t\n";
    private readonly List<string> _items = [.. items];

    private string? Peek() => _items.Count > 0 ? _items[0] : null;

    private string? Next()
    {
        if (_items.Count == 0)
            return null;
        string item = _items[0];
        _items.RemoveAt(0);
        return item;
    }

    /// <summary><c>peek_nonwhitespace()</c>: the first character of the joined, stripped buffer.</summary>
    public string? PeekNonWhitespaceItem()
    {
        string b = PythonText.Strip(string.Concat(_items));
        return b.Length > 0 ? PythonText.Slice(b, 0, 1) : null;
    }

    /// <summary><c>next_nonwhitespace()</c>.</summary>
    public string? NextNonWhitespaceItem()
    {
        while (true)
        {
            string? p = Next();
            if (p is null)
                return null;
            if (!Whitespace.Contains(p, StringComparison.Ordinal))
                return p;
        }
    }

    /// <summary><c>next_word()</c>.</summary>
    public string? NextWord()
    {
        var word = new StringBuilder();
        string? quoted = null;
        string? first = NextNonWhitespaceItem();
        if (string.IsNullOrEmpty(first))
            return null;
        word.Append(first);
        if (first is "'" or "\"")
            quoted = first;
        else if (Punctuation.Contains(first, StringComparison.Ordinal))
            return first;
        while (true)
        {
            string? c = Peek();
            if (quoted is not null && c == quoted)
            {
                word.Append(Next());
                if (Peek() == quoted)
                    Next();
                else
                    break;
            }
            else if (quoted is not null)
            {
                if (c is null)
                    throw new PythonNonTerminationException("Unterminated quote in a NEXUS word: Biopython 1.88 never returns from this input.");
                word.Append(Next());
            }
            else if (string.IsNullOrEmpty(c) || Punctuation.Contains(c, StringComparison.Ordinal) || Whitespace.Contains(c, StringComparison.Ordinal))
            {
                break;
            }
            else
            {
                word.Append(Next());
            }
        }

        return word.ToString();
    }

    /// <summary><c>rest()</c>: the items joined.</summary>
    public string Rest() => string.Concat(_items);
}

/// <summary><c>Bio.Nexus.Nexus.CharBuffer</c>: reads NEXUS words and characters from a string.</summary>
internal sealed class NexusCharBuffer(string? text) : INexusWordSource
{
    string? INexusWordSource.PeekNonWhitespaceItem() => PeekNonWhitespace()?.ToString();

    string? INexusWordSource.NextNonWhitespaceItem() => NextNonWhitespace()?.ToString();

    private const string Punctuation = "()[]{}\\,;:=*\\'\"`+-<>";
    private const string Whitespace = " \t\n";
    private string _buffer = text ?? "";

    internal static bool IsPunctuation(char c) => Punctuation.Contains(c, StringComparison.Ordinal);

    internal static bool IsWhitespace(char c) => Whitespace.Contains(c, StringComparison.Ordinal);

    internal char? Peek() => _buffer.Length > 0 ? _buffer[0] : null;

    internal char? PeekNonWhitespace()
    {
        string b = PythonText.Strip(_buffer);
        return b.Length > 0 ? b[0] : null;
    }

    // __next__
    internal char? Next()
    {
        if (_buffer.Length == 0)
            return null;
        char c = _buffer[0];
        _buffer = _buffer[1..];
        return c;
    }

    internal char? NextNonWhitespace()
    {
        while (true)
        {
            char? p = Next();
            if (p is null)
                return null;
            if (!IsWhitespace(p.Value))
                return p;
        }
    }

    internal string? NextUntil(string target)
    {
        foreach (char t in target)
        {
            int pos = _buffer.IndexOf(t, StringComparison.Ordinal);
            if (pos >= 0)
            {
                string found = _buffer[..pos];
                _buffer = _buffer[pos..];
                return found;
            }
        }

        return null;
    }

    /// <summary>The next NEXUS word (quotes kept, a doubled quote collapsed), a single punctuation character, or null at the end.</summary>
    /// <exception cref="InvalidOperationException">An unterminated quote: the reference loops for ever appending <c>None</c>.</exception>
    public string? NextWord()
    {
        var word = new StringBuilder();
        char? quoted = null;
        char? first = NextNonWhitespace();
        if (first is null)
            return null;
        word.Append(first.Value);
        if (first is '\'' or '"')
            quoted = first;
        else if (IsPunctuation(first.Value))
            return first.Value.ToString();
        while (true)
        {
            char? c = Peek();
            if (quoted is not null && c == quoted)
            {
                word.Append(Next()!.Value);
                if (Peek() == quoted)
                    Next();
                else
                    break;
            }
            else if (quoted is not null)
            {
                if (c is null)
                    throw new PythonNonTerminationException("Unterminated quote in a NEXUS word: Biopython 1.88 never returns from this input.");
                word.Append(Next()!.Value);
            }
            else if (c is null || IsPunctuation(c.Value) || IsWhitespace(c.Value))
            {
                break;
            }
            else
            {
                word.Append(Next()!.Value);
            }
        }

        return word.ToString();
    }

    internal string Rest() => _buffer;
}
