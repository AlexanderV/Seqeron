using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>StopIteration</c> escaping from a <c>next()</c> that has no handler (the NEXUS matrix parser of Biopython 1.88 runs out of lines inside a row).</summary>
public sealed class PythonStopIterationException() : InvalidOperationException("");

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

    internal bool ContainsKey(TKey key) => _map.ContainsKey(key);

    internal bool TryGetValue(TKey key, out TValue value) => _map.TryGetValue(key, out value!);

    internal IEnumerable<TValue> Values => _keys.Select(k => _map[k]);
}

/// <summary><c>Bio.Nexus.Nexus.CharBuffer</c>: reads NEXUS words and characters from a string.</summary>
internal sealed class NexusCharBuffer(string? text)
{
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
    internal string? NextWord()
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
                    throw new InvalidOperationException("Unterminated quote in a NEXUS word: Biopython 1.88 never returns from this input.");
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
