using System.Globalization;

namespace Seqeron.Genomics.Analysis;

public sealed partial class PrositeProfile
{
    /// <summary>Profile scores of one insert position (K residues of the alphabet + 1 for any other character).</summary>
    private sealed class InsertScores(int alphabetLength)
    {
        public int B0, B1, E0, E1;

        /// <summary>Transition scores, <c>[from * 4 + to]</c>; from: B, M, I, D; to: M, I, D, E.</summary>
        public readonly int[] Transitions =
        [
            0, Forbidden, Forbidden, Forbidden,         // BM BI BD BE
            0, Forbidden, Forbidden, 0,                 // MM MI MD ME
            Forbidden, 0, Forbidden, Forbidden,         // IM II ID IE
            Forbidden, Forbidden, 0, Forbidden,         // DM DI DD DE
        ];

        public readonly int[] Residues = new int[alphabetLength + 1];

        public InsertScores Copy()
        {
            var copy = new InsertScores(Residues.Length - 1) { B0 = B0, B1 = B1, E0 = E0, E1 = E1 };
            Transitions.CopyTo(copy.Transitions, 0);
            Residues.CopyTo(copy.Residues, 0);
            return copy;
        }
    }

    /// <summary>Profile scores of one match position.</summary>
    private sealed class MatchScores(int alphabetLength)
    {
        public int Deletion;
        public char Symbol = 'X';
        public readonly int[] Residues = new int[alphabetLength + 1];

        public MatchScores Copy()
        {
            var copy = new MatchScores(Residues.Length - 1) { Deletion = Deletion, Symbol = Symbol };
            Residues.CopyTo(copy.Residues, 0);
            return copy;
        }
    }

    /// <summary>
    /// Builds a profile from the data blocks of its <c>MA</c> lines. Syntax: Bucher, "A generalised profile syntax for
    /// protein and nucleic acid sequence motifs", version 1.3, Section 3 (<c>profile.txt</c> of the pftools).
    /// </summary>
    private sealed class ProfileReader(string text)
    {
        private const string States = "BMIDE";

        private int _position;
        private string? _alphabet;
        private bool _circular;
        private int? _declaredLength;
        private (bool Unique, int First, int Last)? _disjoint;
        private readonly List<PrositeProfileNormalization> _normalizations = [];
        private readonly List<PrositeProfileCutOff> _cutOffs = [];
        private readonly List<InsertScores> _inserts = [];
        private readonly List<MatchScores> _matches = [];
        private InsertScores? _defaultInsert;
        private MatchScores? _defaultMatch;

        public PrositeProfile Parse()
        {
            SkipWhiteSpace();
            while (_position < text.Length)
            {
                string keyword = ReadKeyword();
                var parameters = ReadParameters(keyword);
                switch (keyword)
                {
                    case "GENERAL_SPEC":
                        ReadGeneralSpec(parameters);
                        break;
                    case "DISJOINT":
                        ReadDisjoint(parameters);
                        break;
                    case "NORMALIZATION":
                        ReadNormalization(parameters);
                        break;
                    case "CUT_OFF":
                        ReadCutOff(parameters);
                        break;
                    case "DEFAULT":
                        ReadDefault(parameters);
                        break;
                    case "I":
                        ReadInsert(parameters);
                        break;
                    case "M":
                        ReadMatch(parameters);
                        break;
                    default:
                        throw Error($"unknown data block /{keyword}:");
                }
            }

            return Build();
        }

        private PrositeProfile Build()
        {
            if (_alphabet is null)
                throw Error("no GENERAL_SPEC data block");
            if (_matches.Count == 0)
                throw Error("no match position (/M:)");
            if (_disjoint is not { } disjoint)
                throw Error("no DISJOINT data block");
            if (!_cutOffs.Exists(c => c.Level == 0))
                throw Error("no CUT_OFF data block for level 0");
            if (_cutOffs.DistinctBy(c => c.Level).Count() != _cutOffs.Count)
                throw Error("two CUT_OFF data blocks have the same LEVEL");
            if (_normalizations.DistinctBy(n => n.Mode).Count() != _normalizations.Count)
                throw Error("two NORMALIZATION data blocks have the same MODE");
            if (_declaredLength is { } declared && declared != _matches.Count)
                throw Error(string.Create(CultureInfo.InvariantCulture, $"LENGTH={declared}, but {_matches.Count} match positions"));
            if (!disjoint.Unique && (disjoint.First < 1 || disjoint.Last > _matches.Count || disjoint.First > disjoint.Last))
                throw Error("DISJOINT: 1 <= N1 <= N2 <= profile length does not hold");

            // A linear profile ends with an insert position. In a circular one the position after the last match is the first one.
            if (_inserts.Count == _matches.Count)
                _inserts.Add(_circular ? _inserts[0] : _defaultInsert!.Copy());
            else if (_circular)
                _inserts[0] = _inserts[^1];

            return new PrositeProfile(_alphabet, _circular, disjoint, _normalizations, _cutOffs, _inserts, _matches);
        }

        #region Data blocks

        private void ReadGeneralSpec(List<Parameter> parameters)
        {
            if (_alphabet is not null)
                throw Error("two GENERAL_SPEC data blocks");
            foreach (Parameter p in parameters)
            {
                switch (p.Name)
                {
                    case "ALPHABET":
                        _alphabet = SequenceCase.ToUpperAscii(p.Quoted());
                        break;
                    case "LENGTH":
                        _declaredLength = p.Integer();
                        break;
                    case "TOPOLOGY":
                        _circular = p.Value switch
                        {
                            "CIRCULAR" => true,
                            "LINEAR" => false,
                            _ => throw Error($"TOPOLOGY={p.Value} is neither LINEAR nor CIRCULAR"),
                        };
                        break;
                }
            }

            if (string.IsNullOrEmpty(_alphabet))
                throw Error("GENERAL_SPEC without ALPHABET");
            if (_alphabet.Distinct().Count() != _alphabet.Length)
                throw Error("ALPHABET repeats a character");
            _defaultInsert = new InsertScores(_alphabet.Length);
            _defaultMatch = new MatchScores(_alphabet.Length);
        }

        private void ReadDisjoint(List<Parameter> parameters)
        {
            string definition = Find(parameters, "DEFINITION")?.Value ?? throw Error("DISJOINT without DEFINITION");
            _disjoint = definition switch
            {
                "UNIQUE" => (true, 0, 0),
                "PROTECT" => (false, Required(parameters, "DISJOINT", "N1").Integer(), Required(parameters, "DISJOINT", "N2").Integer()),
                _ => throw Error($"unknown disjointness definition {definition}"),
            };
        }

        private void ReadNormalization(List<Parameter> parameters)
        {
            string name = Required(parameters, "NORMALIZATION", "FUNCTION").Value;
            PrositeProfileNormalizationFunction function = name switch
            {
                "LINEAR" => PrositeProfileNormalizationFunction.Linear,
                "GLE_ZSCORE" => PrositeProfileNormalizationFunction.GleZScore,
                _ => throw Error($"unknown normalization function {name}"),
            };
            double[] coefficients = Enumerable
                .Range(1, function == PrositeProfileNormalizationFunction.Linear ? 2 : 5)
                .Select(i => Required(parameters, "NORMALIZATION", string.Create(CultureInfo.InvariantCulture, $"R{i}")).Real())
                .ToArray();
            int mode = Find(parameters, "MODE")?.Integer() ?? _normalizations.Count + 1;
            _normalizations.Add(new PrositeProfileNormalization(
                mode, function, coefficients, Find(parameters, "PRIORITY")?.Integer() ?? _normalizations.Count + 1, Find(parameters, "TEXT")?.Quoted() ?? ""));
        }

        private void ReadCutOff(List<Parameter> parameters)
        {
            double[] scores = Find(parameters, "N_SCORE")?.Reals() ?? [];
            int[] modes = Find(parameters, "MODE")?.Integers() ?? [];
            if (scores.Length != modes.Length)
                throw Error("CUT_OFF: N_SCORE and MODE have different numbers of values");
            _cutOffs.Add(new PrositeProfileCutOff(
                Find(parameters, "LEVEL")?.Integer() ?? 0,
                Required(parameters, "CUT_OFF", "SCORE").Integer(),
                modes.Zip(scores).ToDictionary(t => t.First, t => t.Second),
                Find(parameters, "TEXT")?.Quoted() ?? ""));
        }

        private void ReadDefault(List<Parameter> parameters)
        {
            RequireAlphabet();
            foreach (Parameter p in parameters)
            {
                if (p.Name == "SY_M")
                    _defaultMatch!.Symbol = p.Character();
                else if (p.Name != "SY_I" && !SetInsertScore(_defaultInsert!, p) && !SetMatchScore(_defaultMatch!, p))
                    throw Error($"unknown parameter {p.Name} in /DEFAULT:");
            }
        }

        private void ReadInsert(List<Parameter> parameters)
        {
            RequireAlphabet();
            InsertScores insert = _defaultInsert!.Copy();
            foreach (Parameter p in parameters)
            {
                if (p.Name != "SY" && !SetInsertScore(insert, p))
                    throw Error($"unknown parameter {p.Name} in /I:");
            }

            // Two insert positions in a row: a default match position lies between them.
            if (_inserts.Count > _matches.Count)
                _matches.Add(_defaultMatch!.Copy());
            _inserts.Add(insert);
        }

        private void ReadMatch(List<Parameter> parameters)
        {
            RequireAlphabet();
            MatchScores match = _defaultMatch!.Copy();
            foreach (Parameter p in parameters)
            {
                if (p.Name == "SY")
                    match.Symbol = p.Character();
                else if (!SetMatchScore(match, p))
                    throw Error($"unknown parameter {p.Name} in /M:");
            }

            // Two match positions in a row: a default insert position lies between them.
            if (_inserts.Count == _matches.Count)
                _inserts.Add(_defaultInsert!.Copy());
            _matches.Add(match);
        }

        private static bool SetInsertScore(InsertScores insert, Parameter p)
        {
            switch (p.Name)
            {
                case "B0":
                    insert.B0 = p.Score();
                    return true;
                case "B1":
                    insert.B1 = p.Score();
                    return true;
                case "E0":
                    insert.E0 = p.Score();
                    return true;
                case "E1":
                    insert.E1 = p.Score();
                    return true;
                case "I":
                    p.Scores(insert.Residues);
                    return true;
                case "I0":
                    insert.Residues[^1] = p.Score();
                    return true;
                default:
                    int from = p.Name.Length == 2 ? States.IndexOf(p.Name[0]) : -1;
                    int to = p.Name.Length == 2 ? States.IndexOf(p.Name[1]) - 1 : -1;
                    if (from is < 0 or > 3 || to < 0)
                        return false;
                    insert.Transitions[from * 4 + to] = p.Score();
                    return true;
            }
        }

        private static bool SetMatchScore(MatchScores match, Parameter p)
        {
            switch (p.Name)
            {
                case "D":
                    match.Deletion = p.Score();
                    return true;
                case "M":
                    p.Scores(match.Residues);
                    return true;
                case "M0":
                    match.Residues[^1] = p.Score();
                    return true;
                default:
                    return false;
            }
        }

        private void RequireAlphabet()
        {
            if (_alphabet is null)
                throw Error("GENERAL_SPEC must precede the DEFAULT, I and M data blocks");
        }

        private static Parameter? Find(List<Parameter> parameters, string name) => parameters.Find(p => p.Name == name);

        private static Parameter Required(List<Parameter> parameters, string block, string name) =>
            Find(parameters, name) ?? throw Error($"{block} without {name}");

        #endregion

        #region Text units

        private string ReadKeyword()
        {
            int end = text[_position] == '/' ? text.IndexOf(':', _position) : -1;
            if (end < 0)
                throw Error($"a data block (/KEYWORD:) is expected at \"{Excerpt()}\"");
            string keyword = text[(_position + 1)..end].Trim();
            _position = end + 1;
            SkipWhiteSpace();
            return keyword;
        }

        private List<Parameter> ReadParameters(string block)
        {
            List<Parameter> parameters = [];
            while (_position < text.Length && text[_position] != '/')
            {
                int equals = text.IndexOf('=', _position);
                int end = equals < 0 ? -1 : FindEnd(equals + 1);
                string name = end < 0 ? "" : text[_position..equals].Trim();
                if (name.Length == 0 || !name.All(c => char.IsAsciiLetterOrDigit(c) || c == '_'))
                    throw Error($"\"parameter=value;\" is expected at \"{Excerpt()}\"");
                parameters.Add(new Parameter(block, name, text[(equals + 1)..end].Trim()));
                _position = end + 1;
                SkipWhiteSpace();
            }

            return parameters;
        }

        /// <summary>Index of the semicolon that ends the value at <paramref name="start"/>; quoted ones do not count.</summary>
        private int FindEnd(int start)
        {
            bool quoted = false;
            for (int i = start; i < text.Length; i++)
            {
                if (text[i] == '\'')
                    quoted = !quoted;
                else if (text[i] == ';' && !quoted)
                    return i;
            }

            return -1;
        }

        private void SkipWhiteSpace()
        {
            while (_position < text.Length && char.IsWhiteSpace(text[_position]))
                _position++;
        }

        private string Excerpt() => text.Substring(_position, Math.Min(30, text.Length - _position)).ReplaceLineEndings(" ");

        #endregion
    }

    /// <summary>One <c>parameter=value;</c> specification.</summary>
    private sealed record Parameter(string Block, string Name, string Value)
    {
        public int Integer() => int.TryParse(Value, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int value)
            ? value
            : throw Invalid("an integer");

        public int[] Integers() => List(p => p.Integer());

        public double Real() =>
            double.TryParse(Value, NumberStyles.Float, CultureInfo.InvariantCulture, out double value) && double.IsFinite(value)
                ? value
                : throw Invalid("a number");

        public double[] Reals() => List(p => p.Real());

        /// <summary>A profile score: an integer, or <c>*</c> for a forbidden step.</summary>
        public int Score()
        {
            if (Value == "*")
                return Forbidden;
            int score = Integer();
            return Math.Abs((long)score) <= MaxScore ? score : throw Invalid("a score within the supported range");
        }

        /// <summary>Fills the residue scores from one value or one per character of the alphabet.</summary>
        public void Scores(int[] target)
        {
            int alphabetLength = target.Length - 1;
            int[] scores = List(p => p.Score());
            if (scores.Length == 1)
                Array.Fill(target, scores[0], 0, alphabetLength);
            else if (scores.Length == alphabetLength)
                scores.CopyTo(target, 0);
            else
                throw Error($"/{Block}: {Name} has {scores.Length} values, the alphabet has {alphabetLength} characters");
        }

        public string Quoted() => Value.Length >= 2 && Value[0] == '\'' && Value[^1] == '\''
            ? Value[1..^1]
            : throw Invalid("a quoted string");

        public char Character() => Quoted() is [char c] ? c : throw Invalid("a quoted character");

        private T[] List<T>(Func<Parameter, T> read) =>
            Value.Split(',', StringSplitOptions.TrimEntries).Select(v => read(this with { Value = v })).ToArray();

        private FormatException Invalid(string expected) => Error($"/{Block}: {Name}={Value} is not {expected}");
    }

    private static FormatException Error(string message) => new($"PROSITE profile: {message}.");
}
