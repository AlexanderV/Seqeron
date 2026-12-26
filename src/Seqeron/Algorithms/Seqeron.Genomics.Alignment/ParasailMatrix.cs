// The matrix model and the matrix file reader follow parasail 2.6 (memory.c, io.c; BSD-style licence, THIRD-PARTY-NOTICES.md).
using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// A substitution matrix of integer scores for the parasail-style API (<c>parasail_matrix_t</c>): the letters of the alphabet, the map from characters to rows and the scores. A square matrix scores a pair of residues; a
/// position-specific matrix (<see cref="IsPssm"/>) has one row per query position. Matrices made by <see cref="From"/> and <see cref="Create(string, int, int)"/> refuse letters outside their alphabet; the parasail constructors
/// (<see cref="Builtin"/>, <see cref="CreateWithWildcard"/>, <see cref="Parse"/>, <see cref="CreatePssm"/>) score them with the last row, as parasail does.
/// </summary>
public sealed class ParasailMatrix
{
    private const string ResourceName = "Seqeron.Genomics.Alignment.ParasailMatrices.txt";

    private static readonly Lazy<(IReadOnlyList<string> Names, Dictionary<string, ParasailMatrix> ByName)> Builtins = new(LoadBuiltins);

    private readonly int[] _mapper;

    private ParasailMatrix(string name, string alphabet, int size, int[] values, int[] mapper, int min, int max, bool pssm, int length, string? query)
    {
        Name = name;
        Alphabet = alphabet;
        Size = size;
        Values = values;
        _mapper = mapper;
        Min = min;
        Max = max;
        IsPssm = pssm;
        Length = length;
        Query = query;
    }

    /// <summary>The name of the matrix (the file path for a matrix read from a file, empty for a created one).</summary>
    public string Name { get; }

    /// <summary>The letters of the columns, in order.</summary>
    public string Alphabet { get; }

    /// <summary>The number of columns.</summary>
    public int Size { get; }

    /// <summary>The number of rows: <see cref="Size"/> for a square matrix, the number of query positions for a position-specific one.</summary>
    public int Length { get; }

    /// <summary>A position-specific matrix (<c>PARASAIL_MATRIX_TYPE_PSSM</c>).</summary>
    public bool IsPssm { get; }

    /// <summary>The query letters a position-specific matrix was made from or read with (<c>*</c> where the file omits them), or null.</summary>
    public string? Query { get; }

    /// <summary>The smallest score.</summary>
    public int Min { get; }

    /// <summary>The largest score.</summary>
    public int Max { get; }

    internal int[] Values { get; }

    /// <summary>The names of the built-in matrices (<c>parasail_matrix_lookup</c>): <c>blosum30</c> ... <c>blosum100</c>, <c>blosumn</c>, <c>pam10</c> ... <c>pam500</c>, <c>nuc44</c>, <c>dnafull</c>.</summary>
    public static IReadOnlyList<string> BuiltinNames => Builtins.Value.Names;

    /// <summary>The value in row <paramref name="row"/> and column <paramref name="column"/>.</summary>
    public int this[int row, int column]
    {
        get
        {
            if ((uint)row >= (uint)Length)
                throw new ArgumentOutOfRangeException(nameof(row));
            if ((uint)column >= (uint)Size)
                throw new ArgumentOutOfRangeException(nameof(column));
            return Values[Size * row + column];
        }
    }

    /// <summary>The built-in matrix of exactly this name, or false.</summary>
    public static bool TryGetBuiltin(string? name, out ParasailMatrix? matrix)
    {
        matrix = null;
        return name is not null && Builtins.Value.ByName.TryGetValue(name, out matrix);
    }

    /// <summary><c>parasail_matrix_lookup</c>: the built-in matrix of exactly this name.</summary>
    /// <exception cref="ArgumentException">No built-in matrix has the name.</exception>
    public static ParasailMatrix Builtin(string name) =>
        TryGetBuiltin(name, out var matrix) ? matrix! : throw new ArgumentException($"'{name}' is not a built-in matrix ({string.Join(", ", BuiltinNames)}).", nameof(name));

    /// <summary>The matrix of <paramref name="matrix"/> (every score must be an integer).</summary>
    /// <exception cref="ArgumentException">The matrix has fractional scores.</exception>
    public static ParasailMatrix From(SubstitutionMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        if (matrix.IsFractional)
            throw new ArgumentException($"The matrix {matrix.Name} has fractional scores; the parasail-style score API takes integer scores.", nameof(matrix));
        string alphabet = SequenceCase.ToUpperAscii(matrix.Alphabet);
        int n = alphabet.Length;
        var scores = new int[n * n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                scores[i * n + j] = matrix.TryGetScore(alphabet[i], alphabet[j], out int s) ? s : 0;
        return Strict(matrix.Name, alphabet, scores);
    }

    /// <summary>The identity matrix of <paramref name="alphabet"/>: <paramref name="match"/> on the diagonal, <paramref name="mismatch"/> elsewhere; other letters are refused.</summary>
    public static ParasailMatrix Create(string alphabet, int match, int mismatch)
    {
        ArgumentException.ThrowIfNullOrEmpty(alphabet);
        string a = new([.. SequenceCase.ToUpperAscii(alphabet).Distinct()]);
        var scores = new int[a.Length * a.Length];
        for (int i = 0; i < a.Length; i++)
            for (int j = 0; j < a.Length; j++)
                scores[i * a.Length + j] = i == j ? match : mismatch;
        return Strict($"{match}/{mismatch}", a, scores);
    }

    /// <summary>The identity matrix over the letters of the sequences given (and nothing else).</summary>
    public static ParasailMatrix Create(IEnumerable<string> sequences, int match, int mismatch) => Create(string.Concat(sequences), match, mismatch);

    /// <summary>
    /// <c>parasail_matrix_create</c> (<c>_case_sensitive</c>): the identity matrix of <paramref name="alphabet"/> with a further row and column of zeros for every other letter (<c>*</c>).
    /// </summary>
    public static ParasailMatrix CreateWithWildcard(string alphabet, int match, int mismatch, bool caseSensitive = false)
    {
        ArgumentNullException.ThrowIfNull(alphabet);
        int n = alphabet.Length, size = n + 1;
        var scores = new int[size * size];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                scores[i * size + j] = i == j ? match : mismatch;
        return new ParasailMatrix(string.Empty, alphabet + "*", size, scores, Mapper(alphabet, n, caseSensitive), Math.Min(match, mismatch), Math.Max(match, mismatch), false, size, null);
    }

    /// <summary>
    /// <c>parasail_matrix_pssm_create</c> (<c>_case_sensitive</c>): a position-specific matrix of <paramref name="length"/> query positions over <paramref name="alphabet"/>; <paramref name="values"/> holds the rows one
    /// after another. Every other letter gets the smallest value of the matrix.
    /// </summary>
    public static ParasailMatrix CreatePssm(string alphabet, ReadOnlySpan<int> values, int length, bool caseSensitive = false)
    {
        ArgumentNullException.ThrowIfNull(alphabet);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(length);
        int n = alphabet.Length, size = n + 1;
        if (values.Length != (long)n * length || n == 0)
            throw new ArgumentException($"{n} letters and {length} positions need {(long)n * length} values.", nameof(values));
        int min = int.MaxValue, max = int.MinValue;
        foreach (int v in values)
        {
            min = Math.Min(min, v);
            max = Math.Max(max, v);
        }

        var scores = new int[checked(size * length)];
        for (int i = 0; i < length; i++)
        {
            values.Slice(i * n, n).CopyTo(scores.AsSpan(i * size));
            scores[i * size + n] = min;
        }

        return new ParasailMatrix(string.Empty, alphabet + "*", size, scores, Mapper(alphabet, n, caseSensitive), min, max, true, length, null);
    }

    /// <summary><c>parasail_matrix_convert_square_to_pssm</c>: the position-specific matrix of <paramref name="query"/> under this square matrix.</summary>
    /// <exception cref="InvalidOperationException">The matrix is already position-specific.</exception>
    public ParasailMatrix ConvertToPssm(string query)
    {
        ArgumentException.ThrowIfNullOrEmpty(query);
        if (IsPssm)
            throw new InvalidOperationException("The matrix is already position-specific.");
        var scores = new int[checked(Size * query.Length)];
        for (int i = 0; i < query.Length; i++)
            Array.Copy(Values, Size * Code(query[i]), scores, Size * i, Size);
        return new ParasailMatrix(Name, Alphabet, Size, scores, _mapper, Min, Max, true, query.Length, query);
    }

    /// <summary>
    /// <c>parasail_matrix_from_file</c> (<c>_case_sensitive</c>) on the content of a matrix file: comment lines (<c>#</c>), a line of column letters and one row per letter (square) or one row per query position, with or without the
    /// query letter (position-specific). The last column also scores every letter that is not in the header. The errors are parasail's.
    /// </summary>
    /// <exception cref="FormatException">The content is not a matrix parasail reads.</exception>
    public static ParasailMatrix Parse(string content, string name = "matrix", bool caseSensitive = false)
    {
        ArgumentNullException.ThrowIfNull(content);
        ArgumentNullException.ThrowIfNull(name);
        const string Prefix = "parasail_matrix_from_file: ";
        int size = content.Length;
        char At(int k) => k < size ? content[k] : '\0';
        int SkipLine(int k)
        {
            while (k < size && content[k] != '\n' && content[k] != '\r')
                k++;
            if (At(k + 1) is '\n' or '\r')
                k++;
            return k;
        }

        string? alphabet = null;
        var query = new System.Text.StringBuilder();
        var values = new List<int>();
        int rows = 0, asize = 0, max = int.MinValue, min = int.MaxValue;
        int i = 0;
        while (i < size)
        {
            char c = content[i];
            if (c == '#')
            {
                i = SkipLine(i);
            }
            else if (char.IsAsciiLetterOrDigit(c) || c is '*' or '-')
            {
                if (alphabet is null)
                {
                    var letters = new System.Text.StringBuilder();
                    for (int k = i; k < size && content[k] is not ('\n' or '\r' or '#'); k++)
                    {
                        char a = content[k];
                        if (a is ' ' or '\t')
                            continue;
                        if (!char.IsAsciiLetter(a) && a != '*')
                            throw new FormatException(Prefix + "poorly formed matrix file alphabet");
                        letters.Append(a);
                    }

                    if (letters.Length == 0)
                        throw new FormatException(Prefix + "poorly formed matrix file alphabet");
                    alphabet = letters.ToString();
                    asize = alphabet.Length;
                    i = SkipLine(i);
                }
                else
                {
                    rows++;
                    if (char.IsAsciiLetter(c) || c == '*')
                    {
                        query.Append(c);
                        i++;
                    }
                    else
                    {
                        query.Append('*');
                    }

                    for (int j = 0; j < asize; j++)
                    {
                        if (!TryReadNumber(content, ref i, out int v))
                            throw new FormatException(Prefix + "poorly formed matrix file");
                        values.Add(v);
                        max = Math.Max(max, v);
                        min = Math.Min(min, v);
                    }
                }
            }
            else if (c is '\n' or '\r')
            {
                if (i + 1 < size && content[i + 1] is '\n' or '\r')
                    i++;
            }
            else if (c is not (' ' or '\t'))
            {
                throw new FormatException(c is > ' ' and < '\u007f'
                    ? Prefix + $"non-alpha character in matrix file ('{c}')"
                    : Prefix + $"non-printing character in matrix file ('{unchecked((sbyte)c).ToString(CultureInfo.InvariantCulture)}')");
            }

            i++;
        }

        if (alphabet is null)
            throw new FormatException(Prefix + "poorly formed matrix file alphabet");
        string queryLetters = query.ToString();
        bool square = asize == queryLetters.Length && alphabet == queryLetters;
        if (square)
        {
            if (values.Count != asize * asize)
                throw new FormatException(Prefix + "matrix is missing values");
            if (rows != asize)
                throw new FormatException(Prefix + "matrix is missing rows");
        }
        else if (values.Count != asize * rows)
        {
            throw new FormatException(Prefix + "matrix is missing values");
        }

        return new ParasailMatrix(name, alphabet, asize, [.. values], Mapper(alphabet, asize - 1, caseSensitive), min, max, !square, rows, queryLetters);
    }

    /// <summary><c>parasail_matrix_from_file</c>: <see cref="Parse"/> on the file at <paramref name="path"/> (its path is the matrix name).</summary>
    /// <exception cref="IOException">The file cannot be read.</exception>
    /// <exception cref="FormatException">The content is not a matrix parasail reads.</exception>
    public static ParasailMatrix FromFile(string path, bool caseSensitive = false)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        return Parse(File.ReadAllText(path, System.Text.Encoding.Latin1), path, caseSensitive);
    }

    /// <summary>The row of <paramref name="c"/>.</summary>
    /// <exception cref="ArgumentException">The letter is outside the alphabet of a matrix that has no row for other letters.</exception>
    internal int Code(char c)
    {
        int index = c < 256 ? _mapper[c] : -1;
        return index >= 0 ? index : throw new ArgumentException($"The letter '{c}' is not in the alphabet '{Alphabet}' of the matrix {Name}.");
    }

    internal int[] Encode(string sequence)
    {
        var codes = new int[sequence.Length];
        for (int i = 0; i < codes.Length; i++)
            codes[i] = Code(sequence[i]);
        return codes;
    }

    internal int Score(int a, int b) => Values[Size * a + b];

    /// <summary>The column of a position-specific matrix that the striped profile of reference code <paramref name="k"/> reads (the code of the k-th alphabet letter).</summary>
    internal int ProfileColumn(int k) => Code(Alphabet[k]);

    private static ParasailMatrix Strict(string name, string alphabet, int[] scores)
    {
        var mapper = new int[256];
        Array.Fill(mapper, -1);
        for (int i = 0; i < alphabet.Length; i++)
        {
            char c = alphabet[i];
            if (c >= 256)
                continue;
            mapper[c] = i;
            if (char.IsAsciiLetterUpper(c))
                mapper[char.ToLowerInvariant(c)] = i;
        }

        int min = scores.Length == 0 ? 0 : scores.Min(), max = scores.Length == 0 ? 0 : scores.Max();
        return new ParasailMatrix(name, alphabet, alphabet.Length, scores, mapper, min, max, false, alphabet.Length, null);
    }

    /// <summary>parasail's mapper: every byte maps to <paramref name="other"/>, the alphabet letters (in both cases unless <paramref name="caseSensitive"/>) to their index.</summary>
    private static int[] Mapper(string alphabet, int other, bool caseSensitive)
    {
        var mapper = new int[256];
        Array.Fill(mapper, other);
        for (int i = 0; i < alphabet.Length; i++)
        {
            char c = alphabet[i];
            if (c >= 256)
                throw new ArgumentException($"The letter '{c}' is not a byte.", nameof(alphabet));
            if (caseSensitive)
            {
                mapper[c] = i;
            }
            else
            {
                mapper[char.IsAsciiLetter(c) ? char.ToUpperInvariant(c) : c] = i;
                mapper[char.IsAsciiLetter(c) ? char.ToLowerInvariant(c) : c] = i;
            }
        }

        return mapper;
    }

    /// <summary>parasail <c>get_num</c>: blanks, then '-' or a digit and at most eight further digits.</summary>
    private static bool TryReadNumber(string text, ref int at, out int value)
    {
        const int TokenMax = 10;
        value = 0;
        int i = at;
        while (i < text.Length && text[i] is ' ' or '\t')
            i++;
        if (i >= text.Length || !(char.IsAsciiDigit(text[i]) || text[i] == '-'))
            return false;
        int start = i++;
        int p;
        for (p = 1; p < TokenMax && i < text.Length && char.IsAsciiDigit(text[i]); p++)
            i++;
        if (p == TokenMax || !int.TryParse(text.AsSpan(start, i - start), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out value))
            return false;
        at = i;
        return true;
    }

    private static (IReadOnlyList<string>, Dictionary<string, ParasailMatrix>) LoadBuiltins()
    {
        using var stream = typeof(ParasailMatrix).Assembly.GetManifestResourceStream(ResourceName)
            ?? throw new InvalidOperationException($"The resource {ResourceName} is missing.");
        using var reader = new StreamReader(stream);
        var names = new List<string>();
        var matrices = new Dictionary<string, ParasailMatrix>(StringComparer.Ordinal);
        while (reader.ReadLine() is { } line)
        {
            if (line.Length == 0 || line[0] == '#')
                continue;
            string[] fields = line.Split(' ');
            string name = fields[0], alphabet = fields[1];
            int size = alphabet.Length;
            var values = new int[size * size];
            for (int i = 0; i < values.Length; i++)
                values[i] = int.Parse(fields[4 + i], CultureInfo.InvariantCulture);
            var mapper = Mapper(alphabet, size - 1, caseSensitive: false);
            matrices.Add(name, new ParasailMatrix(name, alphabet, size, values, mapper,
                int.Parse(fields[2], CultureInfo.InvariantCulture), int.Parse(fields[3], CultureInfo.InvariantCulture), false, size, null));
            names.Add(name);
        }

        return (names, matrices);
    }
}
