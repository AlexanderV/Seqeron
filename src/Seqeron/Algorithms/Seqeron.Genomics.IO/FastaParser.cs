using System.Text;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.IO
{
    /// <summary>
    /// Selectable sequence alphabet for FASTA parsing.
    /// </summary>
    /// <remarks>
    /// Alphabets are defined by their authoritative single-letter code sets:
    /// <list type="bullet">
    /// <item><see cref="StrictDna"/> — A/C/G/T only (default, unchanged historical behaviour).</item>
    /// <item><see cref="IupacNucleotide"/> — NC-IUB (1985) "Nomenclature for Incompletely Specified
    /// Bases in Nucleic Acid Sequences", Nucleic Acids Research 13(9):3021–3030: A C G T U R Y S W K M
    /// B D H V N plus gap '-'.</item>
    /// <item><see cref="Rna"/> — A/C/G/U only.</item>
    /// <item><see cref="Protein"/> — IUPAC amino-acid one-letter codes: 20 standard residues plus
    /// ambiguity codes B (Asx), Z (Glx), J (Xle), X (Xaa), the rare residues U (Sec) and O (Pyl),
    /// and stop '*'.</item>
    /// </list>
    /// </remarks>
    public enum SequenceAlphabet
    {
        /// <summary>Strict DNA: only A, C, G, T (default; matches the historical DNA-only parser).</summary>
        StrictDna = 0,

        /// <summary>IUPAC nucleotide codes (A C G T U R Y S W K M B D H V N) plus the gap symbol '-'.</summary>
        IupacNucleotide = 1,

        /// <summary>RNA: only A, C, G, U.</summary>
        Rna = 2,

        /// <summary>IUPAC amino-acid one-letter codes (20 standard + B Z J X U O) plus stop '*'.</summary>
        Protein = 3,

        /// <summary>
        /// No alphabet check: every non-whitespace character of a sequence line is kept (Biopython
        /// <c>SeqIO</c> FASTA parsers do not validate residues).
        /// </summary>
        Any = 4
    }

    /// <summary>
    /// Options for the <see cref="FastaRecord"/> reading paths of <see cref="FastaParser"/>.
    /// </summary>
    public sealed record FastaReadOptions
    {
        /// <summary>Alphabet the sequences are validated against (default: strict DNA).</summary>
        public SequenceAlphabet Alphabet { get; init; } = SequenceAlphabet.StrictDna;

        /// <summary>
        /// Keep the sequence letters as written (Biopython behaviour; soft-masking survives).
        /// Default <c>false</c>: ASCII letters are mapped to upper case (NCBI BLAST query-input rule).
        /// Validation is case-insensitive either way.
        /// </summary>
        public bool PreserveCase { get; init; }

        /// <summary>
        /// Accept the legacy Pearson form in which the first record is introduced by a ';' title line
        /// instead of '&gt;' (fasta36 <c>agetlib</c>: the first line beginning with '&gt;' or ';' is the
        /// title of the first record; later ';' lines are comments). Default <c>false</c>: ';' lines are
        /// always comments (Biopython "fasta-pearson").
        /// </summary>
        public bool LegacySemicolonTitle { get; init; }
    }

    /// <summary>
    /// Parser for FASTA format - the standard format for biological sequences.
    /// </summary>
    /// <remarks>
    /// The default <see cref="Parse(string)"/> / <see cref="ParseFile(string)"/> /
    /// <see cref="ParseFileAsync(string)"/> path is strict DNA-only and unchanged: it returns
    /// <see cref="FastaEntry"/> instances backed by <see cref="DnaSequence"/> (A/C/G/T only).
    /// The opt-in <see cref="SequenceAlphabet"/> overloads return <see cref="FastaRecord"/> and
    /// accept RNA, protein, or IUPAC-ambiguous nucleotide FASTA. A title line with no sequence lines is
    /// a record with an empty sequence on every path (Biopython <c>SeqIO</c> FASTA parsers).
    /// </remarks>
    public static class FastaParser
    {
        // --- Authoritative alphabet code sets ---------------------------------------------------

        /// <summary>
        /// Parses a FASTA string into DNA sequences.
        /// </summary>
        /// <remarks>
        /// Lines whose first character is ';' are comment lines and are ignored (original Pearson
        /// FASTA convention: <c>agetlib</c> in fasta36 <c>src/nmgetlib.c</c> skips them; Biopython
        /// <c>SeqIO</c> "fasta-pearson" likewise). Text before the first '>' is ignored.
        /// </remarks>
        public static IEnumerable<FastaEntry> Parse(string fastaContent)
        {
            if (string.IsNullOrWhiteSpace(fastaContent))
                yield break;

            using var reader = new StringReader(fastaContent);
            foreach (var (header, sequence) in ReadRawRecords(reader))
            {
                yield return CreateEntry(header, sequence);
            }
        }

        /// <summary>
        /// Parses a FASTA file into DNA sequences.
        /// </summary>
        public static IEnumerable<FastaEntry> ParseFile(string filePath)
        {
            using var reader = CompressedTextInput.OpenText(filePath);
            foreach (var (header, sequence) in ReadRawRecords(reader))
            {
                yield return CreateEntry(header, sequence);
            }
        }

        /// <summary>
        /// Reads sequences from a FASTA file asynchronously.
        /// </summary>
        public static async IAsyncEnumerable<FastaEntry> ParseFileAsync(string filePath)
        {
            using var reader = CompressedTextInput.OpenText(filePath);
            await foreach (var (header, sequence) in ReadRawRecordsAsync(reader))
            {
                yield return CreateEntry(header, sequence);
            }
        }

        // --- Opt-in alphabet-aware overloads ---------------------------------------------------

        /// <summary>
        /// Parses a FASTA string under a selectable <paramref name="alphabet"/>, returning
        /// <see cref="FastaRecord"/> instances whose raw (uppercased) sequence string is validated
        /// against the chosen alphabet. Out-of-alphabet characters throw <see cref="ArgumentException"/>.
        /// </summary>
        /// <remarks>
        /// <see cref="SequenceAlphabet.StrictDna"/> reproduces the default DNA-only behaviour
        /// (A/C/G/T only). The other alphabets are opt-in.
        /// </remarks>
        public static IEnumerable<FastaRecord> Parse(string fastaContent, SequenceAlphabet alphabet)
        {
            if (string.IsNullOrWhiteSpace(fastaContent))
                yield break;

            using var reader = new StringReader(fastaContent);
            foreach (var (header, sequence) in ReadRawRecords(reader))
            {
                yield return CreateRecord(header, sequence, alphabet);
            }
        }

        /// <summary>
        /// Parses a FASTA file under a selectable <paramref name="alphabet"/>.
        /// </summary>
        public static IEnumerable<FastaRecord> ParseFile(string filePath, SequenceAlphabet alphabet)
        {
            using var reader = CompressedTextInput.OpenText(filePath);
            foreach (var (header, sequence) in ReadRawRecords(reader))
            {
                yield return CreateRecord(header, sequence, alphabet);
            }
        }

        /// <summary>
        /// Reads sequences from a FASTA file asynchronously under a selectable <paramref name="alphabet"/>.
        /// </summary>
        public static async IAsyncEnumerable<FastaRecord> ParseFileAsync(string filePath, SequenceAlphabet alphabet)
        {
            using var reader = CompressedTextInput.OpenText(filePath);
            await foreach (var (header, sequence) in ReadRawRecordsAsync(reader))
            {
                yield return CreateRecord(header, sequence, alphabet);
            }
        }

        // --- Opt-in reader options (case preservation, legacy ';' title) ------------------------

        /// <summary>
        /// Parses a FASTA string under the given <see cref="FastaReadOptions"/>.
        /// </summary>
        public static IEnumerable<FastaRecord> Parse(string fastaContent, FastaReadOptions options)
        {
            ArgumentNullException.ThrowIfNull(options);
            return Iterate(fastaContent, options);

            static IEnumerable<FastaRecord> Iterate(string fastaContent, FastaReadOptions options)
            {
                if (string.IsNullOrWhiteSpace(fastaContent))
                    yield break;

                using var reader = new StringReader(fastaContent);
                foreach (var (header, sequence) in ReadRawRecords(reader, options.LegacySemicolonTitle))
                {
                    yield return CreateRecord(header, sequence, options.Alphabet, options.PreserveCase);
                }
            }
        }

        /// <summary>
        /// Parses a FASTA file under the given <see cref="FastaReadOptions"/>.
        /// </summary>
        public static IEnumerable<FastaRecord> ParseFile(string filePath, FastaReadOptions options)
        {
            ArgumentNullException.ThrowIfNull(options);
            return Iterate(filePath, options);

            static IEnumerable<FastaRecord> Iterate(string filePath, FastaReadOptions options)
            {
                using var reader = CompressedTextInput.OpenText(filePath);
                foreach (var (header, sequence) in ReadRawRecords(reader, options.LegacySemicolonTitle))
                {
                    yield return CreateRecord(header, sequence, options.Alphabet, options.PreserveCase);
                }
            }
        }

        /// <summary>
        /// Reads a FASTA file asynchronously under the given <see cref="FastaReadOptions"/>.
        /// </summary>
        public static IAsyncEnumerable<FastaRecord> ParseFileAsync(string filePath, FastaReadOptions options)
        {
            ArgumentNullException.ThrowIfNull(options);
            return Iterate(filePath, options);

            static async IAsyncEnumerable<FastaRecord> Iterate(string filePath, FastaReadOptions options)
            {
                using var reader = CompressedTextInput.OpenText(filePath);
                await foreach (var (header, sequence) in ReadRawRecordsAsync(reader, options.LegacySemicolonTitle))
                {
                    yield return CreateRecord(header, sequence, options.Alphabet, options.PreserveCase);
                }
            }
        }

        /// <summary>
        /// Writes sequences to FASTA format.
        /// </summary>
        /// <param name="entries">Entries to serialize.</param>
        /// <param name="lineWidth">
        /// Maximum sequence characters per line (default 80). <c>0</c> disables wrapping and writes each
        /// sequence on a single line (Biopython <c>FastaWriter(wrap=0)</c> convention). Negative values
        /// throw <see cref="ArgumentOutOfRangeException"/>.
        /// </param>
        public static string ToFasta(IEnumerable<FastaEntry> entries, int lineWidth = 80)
        {
            ArgumentNullException.ThrowIfNull(entries);
            ValidateLineWidth(lineWidth);
            var sb = new StringBuilder();
            foreach (var entry in entries)
                AppendRecord(sb, entry.Header, entry.Sequence.Sequence, lineWidth);
            return sb.ToString();
        }

        /// <summary>
        /// Writes alphabet-typed <see cref="FastaRecord"/>s (RNA, protein, IUPAC nucleotide, …) to FASTA
        /// format. Same layout and <paramref name="lineWidth"/> semantics as
        /// <see cref="ToFasta(IEnumerable{FastaEntry}, int)"/>.
        /// </summary>
        public static string ToFasta(IEnumerable<FastaRecord> records, int lineWidth = 80)
        {
            ArgumentNullException.ThrowIfNull(records);
            ValidateLineWidth(lineWidth);
            var sb = new StringBuilder();
            foreach (var record in records)
                AppendRecord(sb, record.Header, record.Sequence, lineWidth);
            return sb.ToString();
        }

        /// <summary>
        /// Writes sequences to a FASTA file.
        /// </summary>
        public static void WriteFile(string filePath, IEnumerable<FastaEntry> entries, int lineWidth = 80)
        {
            File.WriteAllText(filePath, ToFasta(entries, lineWidth));
        }

        /// <summary>
        /// Writes alphabet-typed <see cref="FastaRecord"/>s to a FASTA file.
        /// </summary>
        public static void WriteFile(string filePath, IEnumerable<FastaRecord> records, int lineWidth = 80)
        {
            File.WriteAllText(filePath, ToFasta(records, lineWidth));
        }

        private static void ValidateLineWidth(int lineWidth)
        {
            // A zero step would never advance the wrap loop; Biopython treats wrap=0 as "no wrapping"
            // and rejects negative widths.
            if (lineWidth < 0)
                throw new ArgumentOutOfRangeException(nameof(lineWidth), lineWidth,
                    "Line width must be non-negative (0 = no wrapping).");
        }

        private static void AppendRecord(StringBuilder sb, string header, string seq, int lineWidth)
        {
            // Emit '\n' explicitly (not AppendLine/Environment.NewLine) so FASTA output is
            // byte-identical across platforms — sequence files must not carry OS-dependent CRLF.
            sb.Append('>').Append(header).Append('\n');

            if (lineWidth == 0)
            {
                sb.Append(seq).Append('\n');
                return;
            }

            for (int i = 0; i < seq.Length; i += lineWidth)
            {
                int len = Math.Min(lineWidth, seq.Length - i);
                sb.Append(seq.AsSpan(i, len)).Append('\n');
            }
        }

        // --- Shared line-oriented record reader (single state machine for sync + async paths) ---

        private static IEnumerable<(string Header, string Sequence)> ReadRawRecords(
            TextReader reader, bool legacySemicolonTitle = false)
        {
            var state = new RecordAccumulator(legacySemicolonTitle);
            string? line;
            while ((line = reader.ReadLine()) != null)
            {
                if (state.Accept(line, out var completed))
                    yield return completed;
            }

            if (state.TryFlush(out var last))
                yield return last;
        }

        private static async IAsyncEnumerable<(string Header, string Sequence)> ReadRawRecordsAsync(
            TextReader reader, bool legacySemicolonTitle = false)
        {
            var state = new RecordAccumulator(legacySemicolonTitle);
            string? line;
            while ((line = await reader.ReadLineAsync().ConfigureAwait(false)) != null)
            {
                if (state.Accept(line, out var completed))
                    yield return completed;
            }

            if (state.TryFlush(out var last))
                yield return last;
        }

        /// <summary>
        /// Line-oriented FASTA state machine: a '>' line starts a record (header = rest of line,
        /// trimmed); ';' lines are comments (except a legacy ';' title of the first record, when
        /// enabled); any other line contributes its non-whitespace characters to the current
        /// sequence. A record is emitted for every title line, with an empty sequence when no sequence
        /// line follows (Biopython); text before the first title is ignored.
        /// </summary>
        private sealed class RecordAccumulator
        {
            private readonly bool _legacySemicolonTitle;
            private string? _header;
            private readonly StringBuilder _sequence = new();

            public RecordAccumulator(bool legacySemicolonTitle) => _legacySemicolonTitle = legacySemicolonTitle;

            public bool Accept(string line, out (string Header, string Sequence) completed)
            {
                if (line.StartsWith('>'))
                {
                    bool ready = TryFlush(out completed);
                    _header = line.Substring(1).Trim();
                    _sequence.Clear();
                    return ready;
                }

                completed = default;
                if (line.StartsWith(';'))
                {
                    if (_legacySemicolonTitle && _header == null)
                        _header = line.Substring(1).Trim();
                    return false; // Pearson FASTA comment line.
                }

                if (_header == null)
                    return false; // text before the first title line

                foreach (char c in line)
                {
                    if (!char.IsWhiteSpace(c))
                        _sequence.Append(c);
                }
                return false;
            }

            public bool TryFlush(out (string Header, string Sequence) completed)
            {
                if (_header != null)
                {
                    completed = (_header, _sequence.ToString());
                    return true;
                }

                completed = default;
                return false;
            }
        }

        private static FastaEntry CreateEntry(string header, string sequence)
        {
            var (id, description) = SequenceFormatHelper.SplitTitle(header);
            return new FastaEntry(id, description, new DnaSequence(sequence));
        }

        private static FastaRecord CreateRecord(
            string header, string sequence, SequenceAlphabet alphabet, bool preserveCase = false)
        {
            var (id, description) = SequenceFormatHelper.SplitTitle(header);
            // Lower-case letters are accepted and mapped to upper-case (NCBI/Wikipedia FASTA), matching the
            // DnaSequence/RnaSequence/ProteinSequence constructors. ASCII folding only: ToUpperInvariant maps U+017F 'ſ'
            // to 'S' and U+0131 'ı' to 'I', which would silently turn an invalid character into a residue.
            string normalized = SequenceCase.ToUpperAscii(sequence);
            ValidateAgainstAlphabet(normalized, alphabet);
            return new FastaRecord(id, description, preserveCase ? sequence : normalized, alphabet);
        }

        private static void ValidateAgainstAlphabet(string sequence, SequenceAlphabet alphabet)
        {
            // Canonical Core predicates; the sequence is already upper-case here.
            int invalid = alphabet switch
            {
                SequenceAlphabet.StrictDna => sequence.AsSpan().IndexOfInvalidDna(),
                SequenceAlphabet.Rna => sequence.AsSpan().IndexOfInvalidRna(),
                SequenceAlphabet.IupacNucleotide => IndexOfInvalid(sequence, IsIupacNucleotideOrGap),
                SequenceAlphabet.Protein => IndexOfInvalid(sequence, ProteinSequence.ValidCharacters.Contains),
                SequenceAlphabet.Any => -1,
                _ => throw new ArgumentOutOfRangeException(nameof(alphabet), alphabet, "Unknown sequence alphabet.")
            };

            if (invalid >= 0)
            {
                throw new ArgumentException(
                    $"Invalid character '{sequence[invalid]}' at position {invalid} for alphabet {alphabet}.",
                    nameof(sequence));
            }
        }

        // NC-IUB (1985) nucleotide codes: the 15 DNA codes of IupacHelper plus U (RNA) and the gap '-'.
        private static bool IsIupacNucleotideOrGap(char c) => IupacHelper.IsNucleotideCode(c) || c is 'U' or '-';

        private static int IndexOfInvalid(string sequence, Func<char, bool> isValid)
        {
            for (int i = 0; i < sequence.Length; i++)
            {
                if (!isValid(sequence[i]))
                    return i;
            }
            return -1;
        }
    }

    /// <summary>
    /// Represents a single entry in a FASTA file.
    /// </summary>
    public sealed class FastaEntry
    {
        public FastaEntry(string id, string? description, DnaSequence sequence)
        {
            Id = id;
            Description = description;
            Sequence = sequence;
        }

        /// <summary>
        /// The sequence identifier (first word of header).
        /// </summary>
        public string Id { get; }

        /// <summary>
        /// Optional description (rest of header after ID).
        /// </summary>
        public string? Description { get; }

        /// <summary>
        /// The DNA sequence.
        /// </summary>
        public DnaSequence Sequence { get; }

        /// <summary>
        /// Full header line (ID + Description).
        /// </summary>
        public string Header => Description != null ? $"{Id} {Description}" : Id;

        public override string ToString() => $"{Id} ({Sequence.Length} bp)";
    }

    /// <summary>
    /// Represents a single FASTA record parsed under a selectable <see cref="SequenceAlphabet"/>.
    /// The sequence string (upper-cased unless <see cref="FastaReadOptions.PreserveCase"/>) keeps IUPAC ambiguity codes,
    /// RNA (U), gaps, and protein residues rather than coercing them into a DNA type.
    /// </summary>
    public sealed class FastaRecord
    {
        public FastaRecord(string id, string? description, string sequence, SequenceAlphabet alphabet)
        {
            Id = id;
            Description = description;
            Sequence = sequence;
            Alphabet = alphabet;
        }

        /// <summary>
        /// The sequence identifier (first word of header).
        /// </summary>
        public string Id { get; }

        /// <summary>
        /// Optional description (rest of header after ID).
        /// </summary>
        public string? Description { get; }

        /// <summary>
        /// The sequence string (upper-cased unless case was preserved), validated against <see cref="Alphabet"/>.
        /// </summary>
        public string Sequence { get; }

        /// <summary>
        /// The alphabet the sequence was validated against.
        /// </summary>
        public SequenceAlphabet Alphabet { get; }

        /// <summary>
        /// Full header line (ID + Description).
        /// </summary>
        public string Header => Description != null ? $"{Id} {Description}" : Id;

        public override string ToString() => $"{Id} ({Sequence.Length} residues, {Alphabet})";
    }
}
