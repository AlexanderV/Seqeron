namespace SuffixTree.Esa.Tests.S3;

/// <summary>The counts of one comparison of a definition with its twin: cases, the texts and queries (or patterns) they used, the values compared and the differences found.</summary>
public sealed class Tally
{
    /// <summary>The number of cases compared.</summary>
    public long Cases { get; private set; }

    /// <summary>The number of texts (or documents) used.</summary>
    public long Texts { get; private set; }

    /// <summary>The number of queries or patterns used.</summary>
    public long Queries { get; private set; }

    /// <summary>The number of individual values (positions, lengths, hits) compared.</summary>
    public long Positions { get; private set; }

    /// <summary>The number of cases where the definition and its twin differ.</summary>
    public long Differences { get; private set; }

    /// <summary>The first difference, in full, or null.</summary>
    public string? First { get; private set; }

    /// <summary>Counts one case.</summary>
    public void Count(long texts, long queries, long positions)
    {
        Cases++;
        Texts += texts;
        Queries += queries;
        Positions += positions;
    }

    /// <summary>Records a difference (the first one is kept in full).</summary>
    public void Differ(string description)
    {
        Differences++;
        First ??= description;
    }
}

/// <summary>The one printed line per definition and stage that the registered row R2 asks for.</summary>
public static class S31Report
{
    /// <summary>Writes <c>S31-REPORT definition=.. stage=.. cases=.. texts=.. queries=.. positions=.. differences=..</c> to the test output.</summary>
    public static void Print(string definition, string stage, Tally tally)
        => TestContext.Out.WriteLine($"S31-REPORT definition={definition.Replace(' ', '_')} stage={stage} cases={tally.Cases} texts={tally.Texts} queries={tally.Queries} positions={tally.Positions} differences={tally.Differences}");
}

/// <summary>The pinned seeds of the package.</summary>
public static class S3Seeds
{
    /// <summary>The seed of the default stage, of the pinned hashes and of the golden vectors.</summary>
    public const ulong Default = 0x53335F31UL;

    /// <summary>The seed of the <c>Exhaustive</c> category.</summary>
    public const ulong Exhaustive = 0x53335F32UL;
}
