namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Damages lines of tab-separated text: fields that are missing, doubled, exchanged, cut or replaced by special values, and lines that are missing, doubled or out of order.</summary>
internal sealed class TextLineMutator(Random random)
{
    private static readonly string[] SpecialValues =
    [
        "", "\0", "-1", "0", "1", "2147483647", "2147483648", "-2147483648", "99999999999999999999", "1e400", "NaN", ".", "..", "\t", "\t\t", " ", ",", ";", ":", "|", "\"", "'", "=", "+", "-", "*", "/", "chr", "\u00e9", "\uFEFF", "\r", "N",
        "--", "^", "(", ")", "[", "]", "{", "}", "%", "%2", "gene_id \"\";", "Name=", "@", "#", "# Nreads 5\tNreadsUnique 1\tNreadsMulti 1"
    ];

    /// <summary>One to three changes of a line.</summary>
    public string Line(string line)
    {
        for (int i = random.Next(1, 4); i > 0; i--)
        {
            line = Change(line);
        }

        return line;
    }

    /// <summary>Changes of up to a share of the lines, at least one.</summary>
    public IReadOnlyList<string> Lines(IEnumerable<string> lines, double share)
    {
        List<string> result = [.. lines];
        for (int i = Math.Max(1, (int)(random.NextDouble() * share * result.Count)); i > 0 && result.Count > 0; i--)
        {
            int at = random.Next(result.Count);
            switch (random.Next(12))
            {
                case 0: result.RemoveAt(at); break;
                case 1: result.Insert(at, result[random.Next(result.Count)]); break;
                case 2 when random.Next(10) == 0: result.RemoveRange(at, result.Count - at); break;
                case 3: (result[at], result[0]) = (result[0], result[at]); break;
                case 4: result.Insert(at, SpecialValues[random.Next(SpecialValues.Length)]); break;
                default: result[at] = Line(result[at]); break;
            }
        }

        return result;
    }

    private string Change(string line)
    {
        List<string> fields = [.. line.Split('\t')];
        int field = random.Next(fields.Count), at = random.Next(line.Length + 1), to = random.Next(at, line.Length + 1);
        string value = SpecialValues[random.Next(SpecialValues.Length)];
        switch (random.Next(8))
        {
            case 0: fields[field] = value; break;
            case 1: fields.RemoveAt(field); break;
            case 2: fields.RemoveRange(field, fields.Count - field); break;
            case 3: fields.Insert(field, fields[random.Next(fields.Count)]); break;
            case 4: (fields[0], fields[field]) = (fields[field], fields[0]); break;
            case 5: return line[..at] + value + line[at..];
            case 6: return line[..at] + line[to..];
            default: return line[..at] + (char)random.Next(32, 127) + line[Math.Min(at + 1, line.Length)..];
        }

        return string.Join('\t', fields);
    }
}
