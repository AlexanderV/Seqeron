namespace SuffixTree.Esa;

/// <summary>
/// The options of the seed finder (work package S3.5, O-S3-5): <see cref="MinLength"/> is required (a constructor argument), everything else has a default that changes nothing. Immutable; a value out of range is refused by name
/// when it is set.
/// </summary>
public sealed record SeedOptions
{
    private readonly long _minLength;
    private readonly long _minOccurrences = 1;
    private readonly long _maxOccurrences = long.MaxValue;
    private readonly double _reseedFactor;

    /// <summary>Options with the minimum length of a seed and the defaults for the rest.</summary>
    /// <param name="minLength">The minimum length of a seed, at least 1.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> is below 1.</exception>
    public SeedOptions(long minLength)
    {
        // the argument the caller passed is named by its own name; the init accessor below names the property
        _minLength = minLength >= 1 ? minLength : throw new ArgumentOutOfRangeException(nameof(minLength), minLength, "The minimum length of a seed is at least 1.");
    }

    /// <summary>The minimum length of a seed (the query interval); at least 1.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The value is below 1.</exception>
    public long MinLength
    {
        get => _minLength;
        init => _minLength = value >= 1 ? value : throw new ArgumentOutOfRangeException(nameof(MinLength), value, "The minimum length of a seed is at least 1.");
    }

    /// <summary>
    /// The minimum number of occurrences <c>m</c> in the text of a seed, at least 1 (the default): the matching statistic of a start becomes the length of the longest prefix of the query from it that occurs at least <c>m</c> times (monotone,
    /// so the same walk), and the seeds are the supermaximal matches of that family.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The value is below 1.</exception>
    public long MinOccurrences
    {
        get => _minOccurrences;
        init => _minOccurrences = value >= 1 ? value : throw new ArgumentOutOfRangeException(nameof(MinOccurrences), value, "A seed occurs at least once.");
    }

    /// <summary>
    /// The largest number of occurrences of a seed whose positions are offered (bwa's <c>-c</c>; no maximum by default): a seed above it is reported with its count and without positions (<see cref="Seed.HasPositions"/> is false), it is not
    /// dropped. 0 asks for counts only. A value below <see cref="MinOccurrences"/> is allowed: every seed is then without positions.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The value is negative.</exception>
    public long MaxOccurrences
    {
        get => _maxOccurrences;
        init => _maxOccurrences = value >= 0 ? value : throw new ArgumentOutOfRangeException(nameof(MaxOccurrences), value, "The maximum number of occurrences is not negative.");
    }

    /// <summary>
    /// Re-seeding, the rule of bwa-mem and bwa-mem2 (their <c>-r</c>, 1.5 there); 0 (the default) is off. With a factor <c>f &gt; 0</c>, <c>splitLength = (long)(MinLength * f + 0.499)</c>, and every seed of the first pass of length at least
    /// <c>splitLength</c> that occurs at most <see cref="SeedFinder.ReseedSplitWidth"/> times is re-seeded from its middle <c>QueryStart + Length / 2</c>: the matches that cover the middle and occur at least <c>Count + 1</c> times and that no
    /// other such match contains are reported, those of length at least <see cref="MinLength"/>, with <see cref="Seed.IsReseed"/>. One round (the re-seeds are not re-seeded); two seeds may give the same re-seed, and it is reported for each, as
    /// bwa does. The third round of bwa (<c>-y</c>) is not part of the rule.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The value is negative, not a number or infinite.</exception>
    public double ReseedFactor
    {
        get => _reseedFactor;
        init => _reseedFactor = value >= 0 && double.IsFinite(value) ? value : throw new ArgumentOutOfRangeException(nameof(ReseedFactor), value, "The re-seed factor is 0 (off) or a positive finite number.");
    }
}
