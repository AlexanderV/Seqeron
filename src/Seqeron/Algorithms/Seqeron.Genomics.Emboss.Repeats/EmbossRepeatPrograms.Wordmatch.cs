// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.Repeats;
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.GenomicAnalyzer;

/// <summary>One exact match of <see cref="EmbossRepeatPrograms.Wordmatch"/>: 0-based starts, the match is extended to the right beyond its word.</summary>
/// <param name="Pattern">Index of the pattern sequence (of the <c>-asequence</c> set).</param>
/// <param name="PatternStart">0-based start in the pattern sequence.</param>
/// <param name="QueryStart">0-based start in the query sequence.</param>
/// <param name="Length">Match length (at least the word size).</param>
public sealed record WordmatchHit(int Pattern, int PatternStart, int QueryStart, int Length);

/// <summary>The statistics of one pattern word (<c>EmbPWordRK</c>).</summary>
/// <param name="Word">The word as first read (case kept).</param>
/// <param name="Sequences">The number of pattern sequences (names) that contain the word.</param>
/// <param name="Matches">The number of matches of the word.</param>
/// <param name="TotalLength">The summed length of those matches.</param>
public sealed record WordmatchWordStatistics(string Word, int Sequences, long Matches, long TotalLength);

/// <summary>The result of one query sequence and of the whole run of <see cref="EmbossRepeatPrograms.Wordmatch"/>.</summary>
/// <param name="Matches">Per query sequence, per pattern sequence, the matches in the order the program pushes them.</param>
/// <param name="PatternCount">The number of distinct words of the pattern set (<c>Number of patterns/words found</c>).</param>
/// <param name="AllMatches">The number of matches.</param>
/// <param name="SumLength">The summed match length.</param>
/// <param name="MatchesPerSequence">The matches of each pattern sequence.</param>
/// <param name="Words">The words in the order of the program's sorted pattern table (by Rabin-Karp hash).</param>
public sealed record WordmatchResult(IReadOnlyList<IReadOnlyList<IReadOnlyList<WordmatchHit>>> Matches, int PatternCount, long AllMatches, long SumLength, IReadOnlyList<long> MatchesPerSequence, IReadOnlyList<WordmatchWordStatistics> Words);

public static partial class EmbossRepeatPrograms
{
    #region wordmatch (exact matches of a pattern set against large sequences, Rabin-Karp)

    private const ulong RabinKarpModulus = 1073741789UL;
    private const ulong RabinKarpRadix = 256UL;

    private sealed class WordSeqLocs(int sequence)
    {
        public int Sequence { get; } = sequence;

        public List<int> Locs { get; } = [];

        public long Matches { get; set; }
    }

    private sealed class WordRecord(string word)
    {
        public string Word { get; } = word;

        public Dictionary<string, WordSeqLocs> SeqLocs { get; } = new(StringComparer.Ordinal);

        public ulong Hash { get; set; }

        public long Matches { get; set; }

        public long Length { get; set; }
    }

    /// <summary>
    /// EMBOSS <c>wordmatch</c> (6.6.0; <c>emboss/wordmatch.c</c>, <c>nucleus/embword.c</c> <c>embWordGetTable</c> / <c>embWordRabinKarpInit</c> / <c>embWordRabinKarpSearch</c>; B09 A2-28d, F198): the table of all words of
    /// <paramref name="wordSize"/> symbols of the pattern sequences (the words around the unknown symbol of a sequence's type are left out as in <see cref="SeqMatchAll"/>; a pattern sequence is identified by its NAME: two sequences of one
    /// name share the locations of a word), searched in each query sequence by Rabin-Karp (radix 256, modulus 1073741789, upper-cased symbols). A window whose hash is in the table is verified symbol by symbol and the match is extended to the
    /// right over the pattern sequence; a pattern sequence is not examined again before the end of its last match (the window must end after it: <c>lastlocation</c>), and the symbol after a stop by mismatch counts as scanned.
    /// Words with equal hashes (distinct words of five or more symbols can collide) are not distinguished: the program's binary search returns an arbitrary one of them (this port the first).
    /// </summary>
    /// <param name="patterns">The pattern sequences (<c>-asequence</c>): name and text.</param>
    /// <param name="queries">The query texts (<c>-bsequence</c>).</param>
    /// <param name="wordSize">The word size (<c>-wordsize</c>, default 4, at least 2).</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <param name="nucleotide">The type of the pattern set when it was decided by <c>-snucleotide1</c> / <c>-sprotein1</c> (decides the unknown symbol <c>N</c> / <c>X</c> whose words are left out); null = by the letters of each sequence.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="wordSize"/> &lt; 2.</exception>
    public static WordmatchResult Wordmatch(IReadOnlyList<(string Name, string Text)> patterns, IReadOnlyList<string> queries, int wordSize = 4, CancellationToken cancellationToken = default, bool? nucleotide = null)
    {
        ArgumentNullException.ThrowIfNull(patterns);
        return WordmatchMembers(patterns, [.. patterns.Select(p => nucleotide ?? EmbossSequenceReader.IsNucleotide(p.Text))], queries, wordSize, cancellationToken);
    }

    /// <summary>
    /// <see cref="Wordmatch"/> for the pattern sequences as the command-line runner holds them (read by the multi-format reader, <c>-sreverse</c> and the range of the set already applied): the unknown symbol of the word table of every pattern sequence
    /// is decided by that sequence's own type (<paramref name="nucleotide"/>: <c>embWordGetTable</c> asks <c>ajSeqIsNuc</c> of each).
    /// </summary>
    /// <param name="queries">The query texts, read lazily one by one (the program reads a member of the stream just before its search: <paramref name="onQuery"/> runs between two reads).</param>
    /// <param name="onTable">Called once the table of the words is built, with the number of its words (before the first query is read).</param>
    /// <param name="onQuery">Called after the search of each query (its index, the matches of every pattern sequence): the program writes the alignments of the member before it reads the next one.</param>
    internal static WordmatchResult WordmatchMembers(IReadOnlyList<(string Name, string Text)> patterns, IReadOnlyList<bool> nucleotide, IEnumerable<string> queries, int wordSize, CancellationToken cancellationToken,
        Action<int>? onTable = null, Action<int, IReadOnlyList<WordmatchHit>[]>? onQuery = null)
    {
        ArgumentNullException.ThrowIfNull(patterns);
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentOutOfRangeException.ThrowIfLessThan(wordSize, 2);
        var table = new Dictionary<string, WordRecord>(StringComparer.Ordinal);
        for (int s = 0; s < patterns.Count; s++)
        {
            AlignmentCancellation.Poll(cancellationToken);
            string text = patterns[s].Text;
            if (text.Length < wordSize)
                continue;
            string upper = text.ToUpperInvariant();
            char skip = nucleotide[s] ? 'N' : 'X';
            var allowed = WordTableStarts(upper, wordSize, skip);
            for (int p = 0; p + wordSize <= text.Length; p++)
            {
                if (!allowed[p])
                    continue;
                string key = upper.Substring(p, wordSize);
                if (!table.TryGetValue(key, out var record))
                    table[key] = record = new WordRecord(text.Substring(p, wordSize));
                if (!record.SeqLocs.TryGetValue(patterns[s].Name, out var locs))
                    record.SeqLocs[patterns[s].Name] = locs = new WordSeqLocs(s);
                locs.Locs.Add(p);
            }
        }

        var words = new List<WordRecord>(table.Values);
        foreach (var w in words)
        {
            ulong hash = 0;
            foreach (char c in w.Word)
                hash = (RabinKarpRadix * hash + char.ToUpperInvariant(c)) % RabinKarpModulus;
            w.Hash = hash;
        }

        var sorted = words.OrderBy(w => w.Hash).ToList();          // qsort by hash (stable here; equal hashes are in no defined order in the program)
        var byHash = new Dictionary<ulong, WordRecord>();
        foreach (var w in sorted)
            byHash.TryAdd(w.Hash, w);
        ulong rm = 1;
        for (int i = 1; i <= wordSize - 1; i++)
            rm = RabinKarpRadix * rm % RabinKarpModulus;

        var perQuery = new List<IReadOnlyList<IReadOnlyList<WordmatchHit>>>();
        long all = 0;
        onTable?.Invoke(table.Count);
        if (table.Count > 0)
        {
            int qi = 0;
            foreach (string query in queries)
            {
                AlignmentCancellation.Poll(cancellationToken);
                var lists = new List<WordmatchHit>[patterns.Count];
                for (int i = 0; i < lists.Length; i++)
                    lists[i] = [];
                var lastLocation = new int[patterns.Count];
                all += SearchRabinKarp(query, patterns, byHash, wordSize, rm, lastLocation, lists);
                perQuery.Add(lists);
                onQuery?.Invoke(qi++, lists);
            }
        }

        var perSequence = new long[patterns.Count];
        long sumLength = 0;
        foreach (var w in sorted)
        {
            sumLength += w.Length;
            foreach (var loc in w.SeqLocs.Values)
                perSequence[loc.Sequence] += loc.Matches;
        }

        return new WordmatchResult(perQuery, table.Count, all, sumLength, perSequence, [.. sorted.Select(w => new WordmatchWordStatistics(w.Word, w.SeqLocs.Count, w.Matches, w.Length))]);
    }

    // the C string reads NUL beyond its end (a location of a same-named sequence can lie past the end of the sequence that created the word)
    private static char At(string s, int i) => i < s.Length ? s[i] : '\0';

    // embWordRabinKarpSearch
    private static long SearchRabinKarp(string text, IReadOnlyList<(string Name, string Text)> patterns, Dictionary<ulong, WordRecord> byHash, int plen, ulong rm, int[] lastLocation, List<WordmatchHit>[] lists)
    {
        long matches = 0;
        int tlen = text.Length;
        ulong textHash = 0;
        for (int i = 0; i < plen; i++)
            textHash = (RabinKarpRadix * textHash + (i < tlen ? char.ToUpperInvariant(text[i]) : 0UL)) % RabinKarpModulus;
        for (int i = plen; i <= tlen; i++)
        {
            if (byHash.TryGetValue(textHash, out var word))
            {
                int seq2start = i - plen;
                foreach (var loc in word.SeqLocs.Values)
                {
                    int sidx = loc.Sequence;
                    if (lastLocation[sidx] >= i)
                        continue;
                    string seq = patterns[sidx].Text;
                    int maxloc = 0;
                    foreach (int pos in loc.Locs)
                    {
                        int matchlen = 0;
                        int ii = seq2start;
                        while (matchlen < plen)
                        {
                            if (char.ToUpperInvariant(At(seq, pos + matchlen)) != char.ToUpperInvariant(text[ii++]))
                                break;
                            matchlen++;
                        }

                        if (matchlen < plen)
                            continue;
                        while (ii < tlen && pos + matchlen < seq.Length)
                        {
                            bool equal = char.ToUpperInvariant(seq[pos + matchlen]) == char.ToUpperInvariant(text[ii]);
                            ii++;
                            if (!equal)
                                break;
                            matchlen++;
                        }

                        matches++;
                        lists[sidx].Add(new WordmatchHit(sidx, pos, seq2start, matchlen));
                        if (ii > maxloc)
                            maxloc = ii;
                        word.Length += matchlen;
                        word.Matches++;
                        loc.Matches++;
                    }

                    if (maxloc > 0)
                        lastLocation[sidx] = maxloc;
                }
            }

            if (i < tlen)
                textHash = ((textHash + char.ToUpperInvariant(text[i - plen]) * (RabinKarpModulus - rm)) * RabinKarpRadix + char.ToUpperInvariant(text[i])) % RabinKarpModulus;
        }

        return matches;
    }

    #endregion
}

/// <summary>What a <c>wordmatch</c> run needs besides the sequences.</summary>
/// <param name="Fasta1">The pattern set (<c>-asequence</c>): every FASTA record is a pattern sequence.</param>
/// <param name="Fasta2">The sequences to scan (<c>-bsequence</c>): every FASTA record is scanned.</param>
/// <param name="WordSize"><c>-wordsize</c> (default 4, at least 2).</param>
/// <param name="DumpAlign"><c>-dumpalign</c> (default true): the matches as alignments (<c>match</c> format).</param>
/// <param name="DumpFeature"><c>-dumpfeat</c> (default true): the matches as GFF3 feature files.</param>
/// <param name="CommandLine">The command-line entries printed in the alignment header.</param>
/// <param name="RunDate">The run date; null = now.</param>
/// <param name="Usa1">The first input as typed (printed in the log: <c>a.fa</c>).</param>
/// <param name="Usa2">The second input as typed.</param>
/// <param name="AlignFile">The alignment file name (<c>Report_file:</c>).</param>
/// <param name="AlignFormat">The <c>-aformat</c> (default <c>match</c>).</param>
/// <param name="CancellationToken">Cancellation.</param>
/// <param name="FeatureQualifiers">The feature output qualifiers as typed (<c>-offormat4 embl -offormat5 genbank -ofopenfile4 x</c>, A5-8c3d, F225); null = none.</param>
/// <param name="FeatureFile1">The value of <c>-aoutfeat</c> (default <c>unknown.gff</c>; a <c>format::</c> prefix selects the output format).</param>
/// <param name="FeatureFile2">The value of <c>-boutfeat</c> (default <c>unknown.gff</c>).</param>
/// <param name="SetUsas">The USA of every pattern sequence (<c>fasta::a.fa:qa</c>, shown by <c>-ausashow</c>); null = none.</param>
/// <param name="StreamUsas">The USA of every scanned sequence; null = none.</param>
/// <param name="AlignQualifiers">The qualifiers of the alignment output as the command line gave them (<c>-awidth -aaccshow -adesshow -ausashow -aglobal</c>, the <c>-aformat</c> as typed): the <see cref="EmbossAlignOptions.Width"/>, <see cref="EmbossAlignOptions.ShowAccession"/>, <see cref="EmbossAlignOptions.ShowDescription"/>, <see cref="EmbossAlignOptions.ShowUsa"/>, <see cref="EmbossAlignOptions.Global"/> and <see cref="EmbossAlignOptions.FormatString"/> of this object are used; null = none.</param>
public sealed record EmbossWordmatchRequest(string Fasta1, string Fasta2, int WordSize = 4, bool DumpAlign = true, bool DumpFeature = true, IReadOnlyList<string>? CommandLine = null, DateTime? RunDate = null,
    string Usa1 = "a.fa", string Usa2 = "b.fa", string AlignFile = "stdout", string AlignFormat = "match", CancellationToken CancellationToken = default,
    string? FeatureQualifiers = null, string? FeatureFile1 = null, string? FeatureFile2 = null, EmbossAlignOptions? AlignQualifiers = null,
    IReadOnlyList<string>? SetUsas = null, IReadOnlyList<string>? StreamUsas = null);

/// <summary>The files <c>wordmatch</c> writes.</summary>
/// <param name="Alignments">The <c>-outfile</c> alignment text (empty without <c>-dumpalign</c>).</param>
/// <param name="Log">The <c>-logfile</c> statistics.</param>
/// <param name="FeatureFile1">The <c>-aoutfeat</c> file: the features of the pattern sequences (GFF3).</param>
/// <param name="FeatureFile2">The <c>-boutfeat</c> file: the features of the scanned sequences.</param>
public sealed record EmbossWordmatchOutput(string Alignments, string Log, string FeatureFile1, string FeatureFile2)
{
    /// <summary>The name of the file the first feature output is written to (after the <c>format::</c> prefix, or <c>-ofopenfile</c>); null when no feature file is opened (<c>-nodumpfeat</c>).</summary>
    public string? FeatureFileName1 { get; init; }

    /// <summary>The name of the file the second feature output is written to.</summary>
    public string? FeatureFileName2 { get; init; }

    /// <summary>The matches the program found (with the sequence qualifiers of the inputs applied).</summary>
    public WordmatchResult? Result { get; init; }

    /// <summary>What the program wrote to its alignment output and to its log, in the order it wrote it (the two can be one stream: <c>-logfile stdout -outfile stdout</c>); the concatenation of the alignment parts is <see cref="Alignments"/>, that of the log parts <see cref="Log"/>.</summary>
    public IReadOnlyList<(bool IsLog, string Text)> Segments { get; init; } = [];

    /// <summary>
    /// The feature tables in the order they were written among <see cref="Segments"/> (<c>ajFeattableWrite</c>): <c>Position</c> = the number of segments written before the table, <c>Second</c> = the table of <c>-boutfeat</c>.
    /// Needed when a feature output is the standard output as well.
    /// </summary>
    public IReadOnlyList<(int Position, bool Second, string Text)> FeatureParts { get; init; } = [];

    /// <summary>The lines the program prints to its error stream (the warnings and errors of the feature outputs), without the trailing newline of the last.</summary>
    public IReadOnlyList<string> Messages { get; init; } = [];
}

/// <summary>The files of the EMBOSS 6.6.0 program <c>wordmatch</c> (<c>wordmatch.c</c>; B09 A2-28d, F198): <see cref="EmbossRepeatPrograms.Wordmatch"/> + the alignment writer + the log + the GFF3 feature files.</summary>
public static class EmbossWordmatchPrograms
{
    private static string Int(long v) => v.ToString(CultureInfo.InvariantCulture);

    /// <summary>Runs <c>wordmatch</c>.</summary>
    /// <exception cref="ArgumentException">An input has no FASTA record or the alignment format is unknown.</exception>
    public static EmbossWordmatchOutput Run(EmbossWordmatchRequest r)
    {
        ArgumentNullException.ThrowIfNull(r);
        var (inputs, rq) = EmbossSequenceQualifiers.ParseInputsAndReport("wordmatch", r.FeatureQualifiers, true);
        return Run(r, inputs, rq);
    }

    /// <summary>Runs <c>wordmatch</c> with the qualifiers of the inputs and of the feature outputs already resolved (the command-line runner reads them from its ACD arguments).</summary>
    /// <exception cref="ArgumentException">An input has no FASTA record or the alignment format is unknown.</exception>
    public static EmbossWordmatchOutput Run(EmbossWordmatchRequest r, IReadOnlyList<EmbossSequenceQualifiers> inputs, EmbossReportQualifiers rq)
    {
        ArgumentNullException.ThrowIfNull(r);
        ArgumentNullException.ThrowIfNull(r.Fasta1);
        ArgumentNullException.ThrowIfNull(r.Fasta2);
        var records1 = EmbossFastaReader.Read(r.Fasta1);
        var records2 = EmbossFastaReader.Read(r.Fasta2);
        if (records1.Count == 0 || records2.Count == 0)
            throw new ArgumentException("An input has no FASTA record.", nameof(r));
        bool qualified = inputs.Any(i => i != EmbossSequenceQualifiers.None);
        bool nuc = EmbossSequenceReader.IsNucleotide(EmbossSequenceReader.Clean(records1[0].Text));
        List<WordmatchSequence> set, queries;
        if (qualified)
        {
            // acdSetSeqset / acdSetSeqall (A5-8c3e, F239): the qualifiers of the first input apply to every member of the set, those of the second to every member of the stream; wordmatch reads the stream
            // member by member without its -sbegin2 / -send2 (measured on 6.6.0: the whole sequence is scanned), and the set's ranges only cut the residues (the positions of the report start at 1 in the cut sequence)
            var (_, v1) = EmbossSetInput.ReadAll([.. records1.Select(x => new EmbossSequence(x.Name, x.Text, x.Description, inputs[0]))], EmbossSequenceType.Any, EmbossInputKind.Set);
            nuc = v1[0].IsNucleotide;
            var (_, v2) = EmbossSetInput.ReadAll([.. records2.Select(x => new EmbossSequence(x.Name, x.Text, x.Description, inputs[1] with { Begin = 0, End = 0 }))], nuc ? EmbossSequenceType.Nucleotide : EmbossSequenceType.StopProtein, EmbossInputKind.Stream);
            set = [.. records1.Select((x, i) => new WordmatchSequence(x.Name, v1[i].Residues, x.Description, v1[i].Reversed, nuc))];
            queries = [.. records2.Select((x, i) => new WordmatchSequence(x.Name, v2[i].Residues, x.Description, v2[i].Reversed, nuc))];
        }
        else
        {
            var type2 = nuc ? EmbossSequenceType.Nucleotide : EmbossSequenceType.StopProtein;
            set = [.. records1.Select(x => new WordmatchSequence(x.Name, EmbossInputSequence.Read(x.Text, null, EmbossSequenceType.Any).Residues, x.Description, false, false))];
            set = [.. set.Select(x => x with { Nucleotide = EmbossSequenceReader.IsNucleotide(x.Text) })];                    // the unknown symbol of each sequence's words is decided by its own letters
            queries = [.. records2.Select(x => new WordmatchSequence(x.Name, EmbossInputSequence.Read(x.Text, null, type2).Residues, x.Description, false, nuc))];
        }

        return Run(r, set, queries, nuc, rq);
    }

    /// <summary>
    /// One sequence of <c>wordmatch</c> as the program holds it: a member of the pattern set (after <c>ajSeqsetTrim</c>) or of the stream (whole).
    /// </summary>
    /// <param name="Name">The name.</param>
    /// <param name="Text">The residues.</param>
    /// <param name="Description">The description.</param>
    /// <param name="Reversed">The sequence is reverse-complemented (<c>-sreverse</c>).</param>
    /// <param name="Nucleotide">The sequence is nucleotide (<c>ajSeqIsNuc</c>: decides the unknown symbol of its words).</param>
    /// <param name="Accession">The accession (<c>-aaccshow</c>).</param>
    /// <param name="Sv">The sequence version.</param>
    /// <param name="ReadMessages">What the reader of the stream said while it read this member (a warning of the format): the program reads between the searches, so these lines come before the messages of the search of the member.</param>
    internal sealed record WordmatchSequence(string Name, string Text, string Description, bool Reversed, bool Nucleotide, string Accession = "", string Sv = "", IReadOnlyList<string>? ReadMessages = null);

    /// <summary>
    /// <c>wordmatch</c> for the sequences as the program holds them (the command-line runner reads them with the multi-format reader of every input format; the text API of <see cref="Run(EmbossWordmatchRequest)"/> reads FASTA records):
    /// the table of the words of <paramref name="set"/>, the search of every member of <paramref name="queries"/>, the alignments, the log and the feature files.
    /// </summary>
    /// <param name="r">The request (its FASTA texts are not read).</param>
    /// <param name="set">The pattern sequences.</param>
    /// <param name="queries">The sequences to scan, read lazily: the program reads each member just before its search and writes its alignments before it reads the next (the reader and the alignment writer share the count of the names they give, B09 WP111, F438).</param>
    /// <param name="nuc">The type of the pattern set (<c>ajSeqsetIsNuc</c>: its first member): decides the feature type and the sequence type of the alignment.</param>
    /// <param name="rq">The feature output qualifiers.</param>
    /// <exception cref="ArgumentException">The alignment format is unknown.</exception>
    /// <param name="trailingMessages">What the reader of the stream said when it found no further sequence (after the last search); asked once the stream is read to its end.</param>
    internal static EmbossWordmatchOutput Run(EmbossWordmatchRequest r, IReadOnlyList<WordmatchSequence> set, IEnumerable<WordmatchSequence> queries, bool nuc, EmbossReportQualifiers rq, Func<IReadOnlyList<string>>? trailingMessages = null,
        Action<Func<string>, Func<string>>? written = null)                             // written: the log file and the second feature file as written at any moment
    {
        if (!EmbossAlignmentWriter.TryParseFormat(r.AlignFormat, out var format))
            throw new ArgumentException($"Unknown alignment format '{r.AlignFormat}'.", nameof(r));
        // the files are created (empty) whether or not -dumpfeat is on
        var out1 = EmbossFeatureOutput.OpenFeatureOutput(r.FeatureFile1 ?? "unknown.gff", rq.FeatureOutputs?[0], "gff");
        var out2 = EmbossFeatureOutput.OpenFeatureOutput(r.FeatureFile2 ?? "unknown.gff", rq.FeatureOutputs?[1], "gff");
        var seen = new List<WordmatchSequence>();
        IEnumerable<string> QueryTexts()
        {
            foreach (var q in queries)
            {
                seen.Add(q);
                yield return q.Text;
            }
        }

        DateTime date = r.RunDate ?? DateTime.Now;

        var log = new StringBuilder();
        var segments = new List<(bool IsLog, string Text)>();
        int logTaken = 0;
        void FlushLog()
        {
            if (log.Length > logTaken)
            {
                segments.Add((true, log.ToString(logTaken, log.Length - logTaken)));
                logTaken = log.Length;
            }
        }

        log.Append("Small sequence/file for constructing target patterns: ").Append(r.Usa1).Append('\n');
        log.Append("Large sequence/file to be scanned for patterns: ").Append(r.Usa2).Append('\n');
        log.Append("Number of sequences in the patterns file: ").Append(Int(set.Count)).Append('\n');
        log.Append("Pattern/word length: ").Append(Int(r.WordSize)).Append('\n');
        // the program sets no matrix (ajAlignSetScoreI only): alignConsStats names the one of the type of the first sequence when it needs it (the pair format, not match or score)
        var q = r.AlignQualifiers;
        var alignOptions = new EmbossAlignOptions
        {
            Program = "wordmatch", NameMulti = q?.NameMulti, NameDefault = q?.NameDefault, CommandLine = r.CommandLine ?? [], RunDate = date, ReportFile = r.AlignFile, IntegerScores = true, SeqExternal = true, UnsetStrings = true, TemporaryUsa = true, MinSequences = 2,
            Width = q?.Width ?? 0, Global = q?.Global ?? false, ShowAccession = q?.ShowAccession ?? false, ShowDescription = q?.ShowDescription ?? false, ShowUsa = q?.ShowUsa ?? false, FormatString = q?.FormatString ?? "",
        };
        var writer = new EmbossAlignmentWriter(format, alignOptions);
        var parts = new List<(int Position, bool Second, string Text)>();
        var tables1 = new List<EmbossFeature>?[set.Count];
        var features2 = new StringBuilder();
        written?.Invoke(log.ToString, features2.ToString);
        var messages = new List<string>();
        var featureState = new EmbossFeatureWriteState();
        int written1 = 0, written2 = 0;
        bool featureOutput = r.DumpFeature;
        string featureType = nuc ? "SO:0000110" : "polypeptide_region";            // ajFeatNew("misc_feature") on a protein table is a polypeptide_region without strand
        char featureStrand = nuc ? '+' : '\0';
        string typeLetter = nuc ? "N" : "P";
        void OnTable(int count)
        {
            if (count > 0)
                log.Append("Number of patterns/words found: ").Append(Int(count)).Append('\n');
        }

        void Table(StringBuilder file, bool second, string text)
        {
            FlushLog();
            file.Append(text);
            parts.Add((segments.Count, second, text));
        }

        // ajSeqallNext reads the member just before its search, and the alignments of the member are written before the next one is read (the names the reader and the set formats give share one count)
        void OnQuery(int qi, IReadOnlyList<WordmatchHit>[] matches)
        {
            var query = seen[qi];
            if (query.ReadMessages is { Count: > 0 } said)
                messages.AddRange(said);
            if (!r.DumpAlign && !r.DumpFeature)
                return;                                                 // check mode: statistics only (the stream is still read to its end)
            for (int i = 0; i < set.Count; i++)
            {
                var hits = matches[i];
                if (hits.Count == 0)
                    continue;
                if (r.DumpAlign)
                {
                    var pairs = hits.Select(h =>
                    {
                        var a = new EmbossAlignedSequence(set[i].Name, set[i].Text.Substring(h.PatternStart, h.Length), h.PatternStart, set[i].Text.Length - h.PatternStart - h.Length, Accession: set[i].Accession, Sv: set[i].Sv, Description: set[i].Description, Usa: r.SetUsas?[i] ?? "", Type: typeLetter, SubOffset: h.PatternStart, Full: set[i].Text);
                        var b = new EmbossAlignedSequence(query.Name, query.Text.Substring(h.QueryStart, h.Length), h.QueryStart, query.Text.Length - h.QueryStart - h.Length, Accession: query.Accession, Sv: query.Sv, Description: query.Description, Usa: r.StreamUsas?[qi] ?? "", Type: typeLetter, SubOffset: h.QueryStart, Full: query.Text);
                        return new EmbossPairAlignment(a with { Reversed = set[i].Reversed }, b with { Reversed = query.Reversed }, h.Length);
                    }).ToList();
                    FlushLog();
                    writer.Write(pairs);
                    segments.Add((false, writer.Take()));
                }

                if (r.DumpFeature)
                {
                    var list1 = tables1[i] ??= [];
                    var list2 = new List<EmbossFeature>();
                    foreach (var h in hits)
                    {
                        list1.Add(new EmbossFeature(featureType, "wordmatch", h.PatternStart + 1, h.PatternStart + h.Length, 1.0, featureStrand, 0, [new("note", query.Name)]));
                        list2.Add(new EmbossFeature(featureType, "wordmatch", h.QueryStart + 1, h.QueryStart + h.Length, 1.0, featureStrand, 0, [new("note", set[i].Name)]));
                    }

                    Table(features2, true, FeatureText(query.Name, query.Text, nuc, list2, date, out2.Format, featureState, ref written2, messages, out2.FormatName, nuc));
                }
            }
        }

        var result = EmbossRepeatPrograms.WordmatchMembers([.. set.Select(x => (x.Name, x.Text))], [.. set.Select(x => x.Nucleotide)], QueryTexts(), r.WordSize, r.CancellationToken, OnTable, OnQuery);
        if (result.PatternCount > 0)
        {
            if (trailingMessages?.Invoke() is { Count: > 0 } trailing)
                messages.AddRange(trailing);
            log.Append("Number of sequences in the file scanned for patterns: ").Append(Int(seen.Count)).Append('\n');
            log.Append("Number of all matches: ").Append(Int(result.AllMatches)).Append(" (wordmatch finds exact matches only)\n");
            var features1 = new StringBuilder();
            if (result.AllMatches > 0)
            {
                log.Append("Sum of match lengths: ").Append(Int(result.SumLength)).Append('\n');
                log.Append("Average match length: ").Append(CFormat.Fixed(result.SumLength * 1.0 / result.AllMatches, 2)).Append('\n');
                log.Append("\nDistribution of the matches among pattern sequences:\n");
                log.Append("----------------------------------------------------\n");
                for (int i = 0; i < set.Count; i++)
                {
                    if (result.MatchesPerSequence[i] > 0)
                        log.Append(set[i].Name.PadRight(42)).Append(": ").Append(Int(result.MatchesPerSequence[i]).PadLeft(8)).Append('\n');
                    if (tables1[i] is { } t)
                        Table(features1, false, FeatureText(set[i].Name, set[i].Text, nuc, t, date, out1.Format, featureState, ref written1, messages, out1.FormatName, nuc));
                }

                log.Append("\nPattern statistics:\n");
                log.Append("-------------------\n");
                log.Append("Pattern ").Append(r.WordSize > 7 ? new string(' ', r.WordSize - 7) : "").Append("  #pat-sequences  #all-matches  avg-match-length\n");
                foreach (var w in result.Words)
                    if (w.Matches > 0)
                        log.Append(w.Word.PadRight(7)).Append(": ").Append(Int(w.Sequences).PadLeft(12)).Append("  ").Append(Int(w.Matches).PadLeft(12)).Append(' ').Append(CFormat.Fixed(w.TotalLength * 1.0 / w.Matches, 2).PadLeft(17)).Append('\n');
            }

            FlushLog();
            string alignments = Close(r, writer, segments);
            CloseFeatures(messages, out1.File, written1, out2.File, written2);
            return new EmbossWordmatchOutput(alignments, log.ToString(), featureOutput ? features1.ToString() : "", featureOutput ? features2.ToString() : "") { FeatureFileName1 = out1.File, FeatureFileName2 = out2.File, Result = result, Segments = segments, FeatureParts = parts, Messages = messages };
        }

        FlushLog();
        string alignmentText = Close(r, writer, segments);
        CloseFeatures(messages, out1.File, written1, out2.File, written2);
        return new EmbossWordmatchOutput(alignmentText, log.ToString(), "", "") { FeatureFileName1 = out1.File, FeatureFileName2 = out2.File, Result = result, Segments = segments, FeatureParts = parts, Messages = messages };
    }

    // ajAlignClose (the tail) when the alignments are dumped; the whole alignment text
    private static string Close(EmbossWordmatchRequest r, EmbossAlignmentWriter writer, List<(bool IsLog, string Text)> segments)
    {
        if (!r.DumpAlign)
            return "";
        string text = writer.Close();
        segments.Add((false, writer.Take()));
        return text;
    }

    // ajFeattabOutDel of the two feature outputs (the pattern set first): a file that got no table is a warning
    private static void CloseFeatures(List<string> messages, string file1, int written1, string file2, int written2)
    {
        if (written1 == 0)
            messages.Add($"Warning: No features written to output file '{file1}'");
        if (written2 == 0)
            messages.Add($"Warning: No features written to output file '{file2}'");
    }

    // the text of one feature table in the output format (ajFeattableWrite): the table of a sequence with its matches; the writers share one static string (state)
    private static string FeatureText(string name, string residues, bool nuc, List<EmbossFeature> features, DateTime date, int format, EmbossFeatureWriteState state, ref int written, List<string> messages, string formatName, bool nucleotide, EmbossSequenceView? view = null)
    {
        var seq = new EmbossReportSequence(name, name, "", "", residues, 1, residues.Length, view?.Offset ?? 0, view?.Reversed ?? false, nuc);
        var table = new EmbossReport(seq, features, !nuc, nuc ? "N" : "P", TableLength: residues.Length, WriteWhenEmpty: true);
        string? text = EmbossReportWriter.WriteFeatureTable(table, format, date, "wordmatch", state, written);
        if (text is not null)
            written++;
        else
            messages.Add($"Error: Feature format '{formatName}' not supported for {(nucleotide ? "nucleotide" : "protein")} sequence features");
        return text ?? "";
    }
}
