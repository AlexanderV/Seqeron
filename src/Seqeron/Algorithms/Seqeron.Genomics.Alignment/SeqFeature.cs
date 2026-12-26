using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>The kinds of position of <c>Bio.SeqFeature</c> (every one is an integer with a different meaning of its boundary).</summary>
public enum PositionKind
{
    /// <summary><c>ExactPosition</c>.</summary>
    Exact,
    /// <summary><c>UncertainPosition</c> (an <c>ExactPosition</c> that keeps its class when shifted).</summary>
    Uncertain,
    /// <summary><c>UnknownPosition</c> (no value: comparing it with an integer is a <c>TypeError</c>).</summary>
    Unknown,
    /// <summary><c>WithinPosition</c> <c>(left.right)</c>.</summary>
    Within,
    /// <summary><c>BetweenPosition</c> <c>(left^right)</c>.</summary>
    Between,
    /// <summary><c>BeforePosition</c> <c>&lt;n</c>.</summary>
    Before,
    /// <summary><c>AfterPosition</c> <c>&gt;n</c>.</summary>
    After,
    /// <summary><c>OneOfPosition</c> <c>one-of(a,b)</c>.</summary>
    OneOf,
}

/// <summary>
/// A position of Bio.SeqFeature of Biopython 1.88 (B09 WP106, R14-10c): the integer value that arithmetic and comparisons use, and for the fuzzy kinds the extra data (within / between: left and right; one-of: the choices).
/// <see cref="Add"/> is <c>position + offset</c> (the kind is kept), <see cref="Flip"/> is <c>_flip(length)</c> (before and after swap, the choices run backwards), <see cref="ToString"/> / <see cref="Repr"/> are <c>str()</c> / <c>repr()</c>.
/// </summary>
public sealed class Position
{
    private Position(PositionKind kind, BigInteger value, BigInteger left = default, BigInteger right = default, IReadOnlyList<Position>? choices = null)
    {
        Kind = kind;
        Value = value;
        Left = left;
        Right = right;
        Choices = choices ?? [];
    }

    /// <summary>The kind.</summary>
    public PositionKind Kind { get; }

    /// <summary><c>int(position)</c> (meaningless for <see cref="PositionKind.Unknown"/>).</summary>
    public BigInteger Value { get; }

    /// <summary>Within / between: the left bound.</summary>
    public BigInteger Left { get; }

    /// <summary>Within / between: the right bound.</summary>
    public BigInteger Right { get; }

    /// <summary>One-of: the possible positions.</summary>
    public IReadOnlyList<Position> Choices { get; }

    /// <summary><c>ExactPosition(value)</c>.</summary>
    public static Position Exact(BigInteger value) => new(PositionKind.Exact, value);

    /// <summary><c>UncertainPosition(value)</c>.</summary>
    public static Position Uncertain(BigInteger value) => new(PositionKind.Uncertain, value);

    /// <summary><c>UnknownPosition()</c>.</summary>
    public static Position Unknown() => new(PositionKind.Unknown, 0);

    /// <summary><c>BeforePosition(value)</c>.</summary>
    public static Position Before(BigInteger value) => new(PositionKind.Before, value);

    /// <summary><c>AfterPosition(value)</c>.</summary>
    public static Position After(BigInteger value) => new(PositionKind.After, value);

    /// <summary><c>WithinPosition(position, left, right)</c>.</summary>
    /// <exception cref="PythonRuntimeErrorException">Python's <c>RuntimeError</c>: the position is neither left nor right.</exception>
    public static Position Within(BigInteger position, BigInteger left, BigInteger right)
    {
        if (position != left && position != right)
            throw new PythonRuntimeErrorException($"WithinPosition: {PythonInt.Str(position)} should match left {PythonInt.Str(left)} or right {PythonInt.Str(right)}");
        return new(PositionKind.Within, position, left, right);
    }

    /// <summary><c>BetweenPosition(position, left, right)</c>.</summary>
    /// <exception cref="InvalidOperationException">Python's <c>AssertionError</c>: the position is neither left nor right.</exception>
    public static Position Between(BigInteger position, BigInteger left, BigInteger right)
    {
        if (position != left && position != right)
            throw new InvalidOperationException("");
        return new(PositionKind.Between, position, left, right);
    }

    /// <summary><c>OneOfPosition(position, choices)</c>.</summary>
    /// <exception cref="ArgumentException">The position is not one of the choices.</exception>
    public static Position OneOf(BigInteger position, IEnumerable<Position> choices)
    {
        var list = choices.ToList();
        if (!list.Any(c => c.Kind != PositionKind.Unknown && c.Value == position))
            throw new ArgumentException($"OneOfPosition: {PythonInt.Str(position)} should match one of [{string.Join(", ", list.Select(c => c.Repr()))}]");
        return new(PositionKind.OneOf, position, 0, 0, list);
    }

    /// <summary>The position shifted by <paramref name="offset"/> (<c>position + offset</c>).</summary>
    public Position Add(BigInteger offset) => Kind switch
    {
        PositionKind.Unknown => this,
        PositionKind.Within => Within(Value + offset, Left + offset, Right + offset),
        PositionKind.Between => Between(Value + offset, Left + offset, Right + offset),
        PositionKind.OneOf => OneOf(Value + offset, Choices.Select(c => c.Add(offset))),
        _ => new Position(Kind, Value + offset),
    };

    /// <summary><c>position._flip(length)</c>: the position after the parent sequence is reversed.</summary>
    public Position Flip(BigInteger length) => Kind switch
    {
        PositionKind.Unknown => this,
        PositionKind.Within => Within(length - Value, length - Right, length - Left),
        PositionKind.Between => Between(length - Value, length - Right, length - Left),
        PositionKind.OneOf => OneOf(length - Value, Choices.Reverse().Select(c => c.Flip(length))),
        PositionKind.Before => After(length - Value),
        PositionKind.After => Before(length - Value),
        _ => new Position(Kind, length - Value),
    };

    /// <summary><c>str(position)</c> (Python counting).</summary>
    public override string ToString() => Kind switch
    {
        PositionKind.Unknown => "UnknownPosition()",
        PositionKind.Within => $"({PythonInt.Str(Left)}.{PythonInt.Str(Right)})",
        PositionKind.Between => $"({PythonInt.Str(Left)}^{PythonInt.Str(Right)})",
        PositionKind.Before => $"<{PythonInt.Str(Value)}",
        PositionKind.After => $">{PythonInt.Str(Value)}",
        PositionKind.OneOf => "one-of(" + string.Join(",", Choices.Select(c => c.ToString())) + ")",
        _ => PythonInt.Str(Value),
    };

    /// <summary><c>repr(position)</c>.</summary>
    public string Repr() => Kind switch
    {
        PositionKind.Unknown => "UnknownPosition()",
        PositionKind.Within => $"WithinPosition({PythonInt.Str(Value)}, left={PythonInt.Str(Left)}, right={PythonInt.Str(Right)})",
        PositionKind.Between => $"BetweenPosition({PythonInt.Str(Value)}, left={PythonInt.Str(Left)}, right={PythonInt.Str(Right)})",
        PositionKind.Before => $"BeforePosition({PythonInt.Str(Value)})",
        PositionKind.After => $"AfterPosition({PythonInt.Str(Value)})",
        PositionKind.OneOf => $"OneOfPosition({PythonInt.Str(Value)}, choices=[{string.Join(", ", Choices.Select(c => c.Repr()))}])",
        PositionKind.Uncertain => $"UncertainPosition({PythonInt.Str(Value)})",
        _ => $"ExactPosition({PythonInt.Str(Value)})",
    };

    /// <summary>The Python class name of the position (<c>ExactPosition</c> ...).</summary>
    internal string PyName => Kind switch
    {
        PositionKind.Exact => "ExactPosition",
        PositionKind.Uncertain => "UncertainPosition",
        PositionKind.Unknown => "UnknownPosition",
        PositionKind.Within => "WithinPosition",
        PositionKind.Between => "BetweenPosition",
        PositionKind.Before => "BeforePosition",
        PositionKind.After => "AfterPosition",
        _ => "OneOfPosition",
    };

    /// <summary>The integer value of the position; the unknown position has none (Python raises <c>TypeError</c> when it is compared).</summary>
    internal BigInteger Number => Kind == PositionKind.Unknown
        ? throw new PythonTypeErrorException("'<' not supported between instances of 'UnknownPosition' and 'int'")
        : Value;

    /// <summary><c>int(position)</c>: the integer value; the unknown position is a <c>TypeError</c>.</summary>
    /// <exception cref="PythonTypeErrorException">The position is unknown ("int() argument must be a string, a bytes-like object or a real number, not 'UnknownPosition'").</exception>
    public BigInteger ToInteger() => Kind == PositionKind.Unknown
        ? throw new PythonTypeErrorException("int() argument must be a string, a bytes-like object or a real number, not 'UnknownPosition'")
        : Value;

    /// <summary>Python's <c>left &lt; right</c> (or <c>&gt;</c>) of two positions: an unknown one cannot be ordered (<c>TypeError</c> with both class names, left operand first).</summary>
    internal static bool Compare(string op, Position left, Position right)
    {
        if (left.Kind == PositionKind.Unknown || right.Kind == PositionKind.Unknown)
            throw new PythonTypeErrorException($"'{op}' not supported between instances of '{left.PyName}' and '{right.PyName}'");
        return op == "<" ? left.Value < right.Value : left.Value > right.Value;
    }

    /// <summary>Python equality of two positions (integer comparison; <c>UnknownPosition</c> defines no equality, so an unknown position equals only the very same object).</summary>
    internal bool SameValue(Position other) => Kind == PositionKind.Unknown || other.Kind == PositionKind.Unknown ? ReferenceEquals(this, other) : Value == other.Value;
}

/// <summary>Python's <c>TypeError</c> raised inside the feature classes (comparing an unknown position with an integer); <see cref="SeqRecord"/> slicing catches it like the original.</summary>
public sealed class PythonTypeErrorException(string message) : InvalidOperationException(message);

/// <summary>Python's <c>RuntimeError</c> raised by the fuzzy positions of Bio.SeqFeature.</summary>
public sealed class PythonRuntimeErrorException(string message) : InvalidOperationException(message);

/// <summary>Python's <c>AssertionError</c> of an <c>assert</c> statement.</summary>
public sealed class PythonAssertionErrorException(string message = "") : InvalidOperationException(message);

/// <summary><c>Bio.SeqFeature.LocationParserError</c> (a <c>ValueError</c>): a feature location text could not be parsed.</summary>
public sealed class LocationParserException(string message) : ArgumentException(message);

/// <summary>A location of Bio.SeqFeature: a <see cref="SimpleLocation"/> or a <see cref="CompoundLocation"/>.</summary>
public interface ISeqLocation
{
    /// <summary><c>location.start</c>: the leftmost position.</summary>
    Position Start { get; }

    /// <summary><c>location.end</c>: the rightmost position.</summary>
    Position End { get; }

    /// <summary><c>location.strand</c> (+1, -1, 0 or null).</summary>
    int? Strand { get; }

    /// <summary><c>location.ref</c>.</summary>
    string? Ref { get; }

    /// <summary><c>location.ref_db</c>.</summary>
    string? RefDb { get; }

    /// <summary><c>location.parts</c>.</summary>
    IReadOnlyList<SimpleLocation> Parts { get; }

    /// <summary><c>location._shift(offset)</c>.</summary>
    ISeqLocation Shift(BigInteger offset);

    /// <summary><c>location._flip(length)</c>.</summary>
    ISeqLocation Flip(BigInteger length);

    /// <summary><c>len(location)</c>: the letters covered (the gaps of a compound location are not counted).</summary>
    long Length { get; }

    /// <summary><c>list(location)</c>: the parent positions, strand aware.</summary>
    IEnumerable<BigInteger> Positions();

    /// <summary><c>value in location</c>.</summary>
    bool Contains(BigInteger value);

    /// <summary><c>repr(location)</c>.</summary>
    string Repr();

    /// <summary><c>location.strand = value</c> on a copy (a compound location sets every part).</summary>
    /// <exception cref="ArgumentException">The strand is not +1, -1, 0 or null.</exception>
    ISeqLocation WithStrand(int? strand);

    /// <summary><c>location.extract(parent_sequence, references)</c>.</summary>
    /// <exception cref="ArgumentException">A reference is needed but missing or unknown (<c>ValueError</c>); a reverse complement of non-ASCII text (<c>UnicodeEncodeError</c>).</exception>
    PythonSeq Extract(PythonSeq parent, IReadOnlyDictionary<string, PythonSeq>? references = null);

    /// <summary><c>location == other</c>.</summary>
    bool SameAs(ISeqLocation? other);
}

/// <summary><c>Bio.SeqFeature.SimpleLocation</c> of Biopython 1.88: start, end, strand and an optional reference sequence.</summary>
public sealed class SimpleLocation : ISeqLocation
{
    /// <summary>Creates a location.</summary>
    /// <exception cref="ArgumentException">The end lies before the start ("End location (e) must be greater than or equal to start location (s)") or the strand is not +1, -1, 0 or null.</exception>
    public SimpleLocation(Position start, Position end, int? strand = null, string? reference = null, string? referenceDb = null)
    {
        ArgumentNullException.ThrowIfNull(start);
        ArgumentNullException.ThrowIfNull(end);
        if (start.Kind != PositionKind.Unknown && end.Kind != PositionKind.Unknown && start.Value > end.Value)
            throw new ArgumentException($"End location ({end}) must be greater than or equal to start location ({start})");
        if (strand is not (null or 1 or -1 or 0))
            throw new ArgumentException($"Strand should be +1, -1, 0 or None, not {strand}");
        Start = start;
        End = end;
        Strand = strand;
        Ref = reference;
        RefDb = referenceDb;
    }

    /// <summary>A location with exact positions.</summary>
    public SimpleLocation(BigInteger start, BigInteger end, int? strand = null, string? reference = null, string? referenceDb = null)
        : this(Position.Exact(start), Position.Exact(end), strand, reference, referenceDb)
    {
    }

    /// <inheritdoc/>
    public Position Start { get; }

    /// <inheritdoc/>
    public Position End { get; }

    /// <inheritdoc/>
    public int? Strand { get; }

    /// <inheritdoc/>
    public string? Ref { get; }

    /// <inheritdoc/>
    public string? RefDb { get; }

    /// <inheritdoc/>
    public IReadOnlyList<SimpleLocation> Parts => [this];

    /// <summary><c>str(location)</c>: <c>[start:end](strand)</c> with the reference in front.</summary>
    public override string ToString()
    {
        string answer = $"[{Start}:{End}]";
        if (!string.IsNullOrEmpty(Ref) && !string.IsNullOrEmpty(RefDb))
            answer = $"{RefDb}:{Ref}{answer}";
        else if (!string.IsNullOrEmpty(Ref))
            answer = Ref + answer;
        return Strand switch { null => answer, 1 => answer + "(+)", -1 => answer + "(-)", _ => answer + "(?)" };
    }

    /// <inheritdoc/>
    public ISeqLocation WithStrand(int? strand) => new SimpleLocation(Start, End, strand, Ref, RefDb);

    /// <inheritdoc/>
    public PythonSeq Extract(PythonSeq parent, IReadOnlyDictionary<string, PythonSeq>? references = null)
    {
        if (!string.IsNullOrEmpty(Ref) || !string.IsNullOrEmpty(RefDb))
        {
            if (references is null || references.Count == 0)
                throw new ArgumentException($"Feature references another sequence ({Ref ?? "None"}), references mandatory");
            if (Ref is null || !references.TryGetValue(Ref, out var other))
                throw new ArgumentException($"Feature references another sequence ({Ref ?? "None"}), not found in references");
            parent = other;
        }

        var piece = parent.Slice(Start.ToInteger(), End.ToInteger());
        if (piece.Kind == PythonSeqKind.MutableSeq)
            piece = piece with { Kind = PythonSeqKind.Seq };
        return Strand == -1 ? piece.ReverseComplement() : piece;
    }

    /// <inheritdoc/>
    public string Repr()
    {
        string optional = "";
        if (Strand is not null)
            optional += $", strand={Strand}";
        if (Ref is not null)
            optional += $", ref={PythonText.ReprString(Ref)}";
        if (RefDb is not null)
            optional += $", ref_db={PythonText.ReprString(RefDb)}";
        return $"SimpleLocation({Start.Repr()}, {End.Repr()}{optional})";
    }

    /// <inheritdoc/>
    public ISeqLocation Shift(BigInteger offset) => !string.IsNullOrEmpty(Ref) || !string.IsNullOrEmpty(RefDb) ? this : new SimpleLocation(Start.Add(offset), End.Add(offset), Strand);

    /// <inheritdoc/>
    public ISeqLocation Flip(BigInteger length)
    {
        if (!string.IsNullOrEmpty(Ref) || !string.IsNullOrEmpty(RefDb))
            return this;
        int? flipped = Strand switch { 1 => -1, -1 => 1, _ => Strand };
        return new SimpleLocation(End.Flip(length), Start.Flip(length), flipped);
    }

    /// <inheritdoc/>
    public long Length => PythonInt.ToLength(End.ToInteger() - Start.ToInteger());

    /// <inheritdoc/>
    public IEnumerable<BigInteger> Positions()
    {
        _ = Length;     // list(location) asks len() first
        return PositionsCore();
    }

    private IEnumerable<BigInteger> PositionsCore()
    {
        if (Strand == -1)
        {
            for (BigInteger i = End.Value - 1; i >= Start.Value; i--)
                yield return i;
        }
        else
        {
            for (BigInteger i = Start.Value; i < End.Value; i++)
                yield return i;
        }
    }

    /// <inheritdoc/>
    public bool Contains(BigInteger value)
    {
        // value < self.start or value >= self.end (an unknown bound is a TypeError that names the operator)
        if (Start.Kind == PositionKind.Unknown)
            throw new PythonTypeErrorException($"'<' not supported between instances of 'int' and '{Start.PyName}'");
        if (value < Start.Value)
            return false;
        if (End.Kind == PositionKind.Unknown)
            throw new PythonTypeErrorException($"'>=' not supported between instances of 'int' and '{End.PyName}'");
        return value < End.Value;
    }

    /// <inheritdoc/>
    public bool SameAs(ISeqLocation? other) => other is SimpleLocation o && Start.SameValue(o.Start) && End.SameValue(o.End) && Strand == o.Strand && Ref == o.Ref && RefDb == o.RefDb;

    /// <summary><c>location + other</c> of two simple locations: the join of both.</summary>
    public CompoundLocation Add(SimpleLocation other) => new([this, other]);
}

/// <summary><c>Bio.SeqFeature.CompoundLocation</c>: several simple locations joined (or ordered) by an operator.</summary>
public sealed class CompoundLocation : ISeqLocation
{
    private readonly List<SimpleLocation> _parts;

    /// <summary>Creates a compound location.</summary>
    /// <exception cref="ArgumentException">Fewer than two parts ("CompoundLocation should have at least 2 parts, not [...]").</exception>
    public CompoundLocation(IEnumerable<SimpleLocation> parts, string @operator = "join")
    {
        ArgumentNullException.ThrowIfNull(parts);
        _parts = [.. parts];
        Operator = @operator;
        if (_parts.Count < 2)
            throw new ArgumentException($"CompoundLocation should have at least 2 parts, not [{string.Join(", ", _parts.Select(p => p.Repr()))}]");
    }

    /// <summary><c>location.operator</c> (<c>join</c>, <c>order</c>, <c>bond</c>).</summary>
    public string Operator { get; }

    /// <inheritdoc/>
    public IReadOnlyList<SimpleLocation> Parts => _parts;

    /// <inheritdoc/>
    public Position Start => _parts.Skip(1).Aggregate(_parts[0].Start, (m, p) => Position.Compare("<", p.Start, m) ? p.Start : m);

    /// <inheritdoc/>
    public Position End => _parts.Skip(1).Aggregate(_parts[0].End, (m, p) => Position.Compare(">", p.End, m) ? p.End : m);

    /// <inheritdoc/>
    public int? Strand => _parts.Select(p => p.Strand).Distinct().Count() == 1 ? _parts[0].Strand : null;

    /// <inheritdoc/>
    public string? Ref => null;

    /// <inheritdoc/>
    public string? RefDb => null;

    /// <summary><c>str(location)</c>: <c>join{[a:b](+), [c:d](+)}</c>.</summary>
    public override string ToString() => $"{Operator}{{{string.Join(", ", _parts.Select(p => p.ToString()))}}}";

    /// <inheritdoc/>
    public ISeqLocation WithStrand(int? strand) => new CompoundLocation(_parts.Select(p => (SimpleLocation)p.WithStrand(strand)), Operator);

    /// <inheritdoc/>
    public PythonSeq Extract(PythonSeq parent, IReadOnlyDictionary<string, PythonSeq>? references = null)
    {
        var pieces = new List<PythonSeq>();     // every part is extracted before the first addition
        foreach (var part in _parts)
            pieces.Add(part.Extract(parent, references));
        return pieces.Aggregate(PythonSeq.Add);
    }

    /// <inheritdoc/>
    public string Repr() => $"CompoundLocation([{string.Join(", ", _parts.Select(p => p.Repr()))}], {PythonText.ReprString(Operator)})";

    /// <inheritdoc/>
    public ISeqLocation Shift(BigInteger offset) => new CompoundLocation(_parts.Select(p => (SimpleLocation)p.Shift(offset)), Operator);

    /// <inheritdoc/>
    public ISeqLocation Flip(BigInteger length)
    {
        var source = _parts.All(p => p.Strand is null) ? Enumerable.Reverse(_parts) : _parts;
        return new CompoundLocation(source.Select(p => (SimpleLocation)p.Flip(length)), Operator);
    }

    /// <inheritdoc/>
    public long Length => PythonInt.ToLength(_parts.Aggregate(BigInteger.Zero, (sum, p) => sum + p.Length));

    /// <inheritdoc/>
    public IEnumerable<BigInteger> Positions()
    {
        _ = Length;     // list(location) asks len() first
        return _parts.SelectMany(p => p.Positions());
    }

    /// <inheritdoc/>
    public bool Contains(BigInteger value) => _parts.Any(p => p.Contains(value));

    /// <inheritdoc/>
    public bool SameAs(ISeqLocation? other) => other is CompoundLocation o && o._parts.Count == _parts.Count && o.Operator == Operator && _parts.Zip(o._parts).All(t => t.First.SameAs(t.Second));

    /// <summary><c>location + other</c> of a compound and a simple location: the parts joined.</summary>
    public CompoundLocation Add(SimpleLocation other) => new([.. _parts, other], Operator);

    /// <summary><c>location + other</c> of two compound locations.</summary>
    /// <exception cref="ArgumentException">Different operators ("Mixed operators join and order").</exception>
    public CompoundLocation Add(CompoundLocation other)
    {
        if (Operator != other.Operator)
            throw new ArgumentException($"Mixed operators {Operator} and {other.Operator}");
        return new([.. _parts, .. other._parts], Operator);
    }
}

/// <summary>
/// <c>Bio.SeqFeature.SeqFeature</c> of Biopython 1.88 (B09 WP106, R14-10c): a location with type, identifier and qualifiers. <see cref="Shift"/> / <see cref="Flip"/> are <c>_shift</c> / <c>_flip</c> (the qualifiers are copied), <see cref="ToString"/> / <see cref="Repr"/> are
/// <c>str()</c> / <c>repr()</c>, <see cref="SameAs"/> is <c>==</c>. Features are what <see cref="SeqRecord"/> slicing and addition move; <see cref="Extract"/> is <c>extract</c> (F402); <c>translate</c> (it needs the codon tables) is not modelled.
/// </summary>
public sealed class SeqFeature
{
    /// <summary>The identifier of a feature without one.</summary>
    public const string UnknownId = "<unknown id>";

    /// <summary>Creates a feature.</summary>
    /// <param name="location">The location (null when the file had no valid one).</param>
    /// <param name="type">The feature type (<c>CDS</c>, <c>exon</c> ...).</param>
    /// <param name="id">The identifier (default <c>&lt;unknown id&gt;</c>).</param>
    /// <param name="qualifiers">The qualifiers (copied; a value is a string, a number or an array of them).</param>
    public SeqFeature(ISeqLocation? location = null, string type = "", string id = UnknownId, JsonObject? qualifiers = null)
    {
        Location = location;
        Type = type;
        Id = id;
        Qualifiers = qualifiers is null ? [] : (JsonObject)qualifiers.DeepClone();
    }

    /// <summary><c>feature.location</c>.</summary>
    public ISeqLocation? Location { get; }

    /// <summary><c>feature.type</c>.</summary>
    public string Type { get; }

    /// <summary><c>feature.id</c>.</summary>
    public string Id { get; }

    /// <summary><c>feature.qualifiers</c>.</summary>
    public JsonObject Qualifiers { get; }

    /// <summary><c>feature.extract(parent_sequence, references)</c>.</summary>
    /// <exception cref="ArgumentException">The feature has no location ("The feature's .location is None. Check the sequence file for a valid location.") or the location fails (see <see cref="ISeqLocation.Extract"/>).</exception>
    public PythonSeq Extract(PythonSeq parent, IReadOnlyDictionary<string, PythonSeq>? references = null)
        => (Location ?? throw new ArgumentException("The feature's .location is None. Check the sequence file for a valid location.")).Extract(parent, references);

    /// <summary><c>feature._shift(offset)</c>: a copy with the location shifted.</summary>
    /// <exception cref="PythonAttributeErrorException">The feature has no location (Python's <c>AttributeError</c>).</exception>
    public SeqFeature Shift(BigInteger offset) => new(Need("_shift").Shift(offset), Type, Id, Qualifiers);

    /// <summary><c>feature._flip(length)</c>: a copy for the reversed parent sequence of that length.</summary>
    public SeqFeature Flip(BigInteger length) => new(Need("_flip").Flip(length), Type, Id, Qualifiers);

    private ISeqLocation Need(string member) => Location ?? throw new PythonAttributeErrorException($"'NoneType' object has no attribute '{member}'");

    /// <summary><c>len(feature)</c>.</summary>
    public long Length => (Location ?? throw new PythonTypeErrorException("object of type 'NoneType' has no len()")).Length;

    /// <summary><c>feature == other</c>: identifier, type, location and qualifiers.</summary>
    public bool SameAs(SeqFeature? other) => other is not null && Id == other.Id && Type == other.Type && (Location is null ? other.Location is null : Location.SameAs(other.Location)) && JsonNode.DeepEquals(Qualifiers, other.Qualifiers);

    /// <summary><c>repr(feature)</c>.</summary>
    public string Repr()
    {
        var sb = new StringBuilder("SeqFeature(").Append(Location is null ? "None" : Location.Repr());
        if (Type.Length > 0)
            sb.Append(", type=").Append(PythonText.ReprString(Type));
        if (Id.Length > 0 && Id != UnknownId)
            sb.Append(", id=").Append(PythonText.ReprString(Id));
        if (Qualifiers.Count > 0)
            sb.Append(", qualifiers=...");
        return sb.Append(')').ToString();
    }

    /// <summary><c>str(feature)</c>: type, location, identifier and the qualifiers sorted by key.</summary>
    public override string ToString()
    {
        var sb = new StringBuilder();
        sb.Append("type: ").Append(Type).Append('\n');
        sb.Append("location: ").Append(Location is null ? "None" : Location.ToString()).Append('\n');
        if (Id.Length > 0 && Id != UnknownId)
            sb.Append("id: ").Append(Id).Append('\n');
        sb.Append("qualifiers:\n");
        foreach (var kv in Qualifiers.OrderBy(kv => kv.Key, StringComparer.Ordinal))
            sb.Append("    Key: ").Append(kv.Key).Append(", Value: ").Append(PythonText.Str(kv.Value)).Append('\n');
        return sb.ToString();
    }
}
