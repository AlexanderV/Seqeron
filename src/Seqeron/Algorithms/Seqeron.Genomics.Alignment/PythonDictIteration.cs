namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The loop <c>for k in d: d[prefix + "." + k] = d[k]; del d[k]</c> of <c>Bio.Nexus.Nexus.combine</c> on a CPython 3.13 dictionary: the entries array of the dictionary (an insertion appends an entry, a deletion leaves a hole, a full
/// array is compacted into a table of <c>2^ceil(log2(3 * used))</c> slots, at least 8, with two thirds of the slots usable), and the iterator (it walks the entries by position, remembers the size of the dictionary at its creation and the number
/// of keys it may still return). The loop never ends cleanly on a non-empty dictionary: it stops with <c>RuntimeError</c>, with the message of the check that fires first.
/// </summary>
internal static class PythonDictIteration
{
    private sealed class Entry(string key)
    {
        internal string Key { get; } = key;

        internal bool Live { get; set; } = true;
    }

    private static int Usable(int slots) => slots * 2 / 3;

    private static int SlotsFor(int minimum)
    {
        int slots = 8;
        while (slots < minimum)
            slots <<= 1;
        return slots;
    }

    /// <summary>Runs the loop on a dictionary built by inserting <paramref name="keys"/> in order (distinct keys); the result is the error message (null when the loop ends without error, which only an empty dictionary does)
    /// and the keys of the dictionary at that moment.</summary>
    internal static (string? Error, List<string> Keys) RenameWithPrefix(IReadOnlyList<string> keys, string prefix)
    {
        var entries = new List<Entry>();
        int slots = 0;
        int usable = 0;
        int used = 0;

        void Insert(string key)
        {
            var existing = entries.FirstOrDefault(e => e.Live && e.Key == key);
            if (existing is not null)
                return;
            if (slots == 0)
            {
                slots = 8;
                usable = Usable(slots);
            }
            else if (usable <= 0)
            {
                // dictresize: the live entries are packed
                slots = SlotsFor(used * 3);
                entries.RemoveAll(e => !e.Live);
                usable = Usable(slots) - entries.Count;
            }

            entries.Add(new Entry(key));
            usable--;
            used++;
        }

        foreach (string key in keys)
            Insert(key);

        int iteratorUsed = used;
        int remaining = used;
        int position = 0;
        while (true)
        {
            if (iteratorUsed != used)
                return ("dictionary changed size during iteration", Live());
            int i = position;
            while (i < entries.Count && !entries[i].Live)
                i++;
            if (i >= entries.Count)
                return (null, Live());
            if (remaining == 0)
                return ("dictionary keys changed during iteration", Live());
            position = i + 1;
            remaining--;
            string key = entries[i].Key;
            Insert(prefix + "." + key);
            var old = entries.First(e => e.Live && e.Key == key);
            old.Live = false;
            used--;
        }

        List<string> Live() => [.. entries.Where(e => e.Live).Select(e => e.Key)];
    }
}
