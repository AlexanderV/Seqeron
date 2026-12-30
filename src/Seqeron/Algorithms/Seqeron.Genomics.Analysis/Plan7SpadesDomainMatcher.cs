using System.Globalization;
using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// The profile search of the SPAdes HMM stage (<c>spades.py --custom-hmms</c>, <c>--corona</c>, <c>--bio</c>) on the Plan7 <c>hmmsearch</c> port,
/// with the pipeline settings of <c>hmmer::HMMMatcher</c> (ablab/spades 3.15.5, <c>common/hmm/hmmmatcher.cpp</c>): gathering cutoffs, F1 0.02,
/// F2 0.001 and F3 = F2 (the reference passes <c>cfg.F2</c> as F3), and one random generator per model that is never re-seeded. The models are read
/// from files supplied by the caller (for example the ones a SPAdes installation ships under <c>share/spades</c>); the library embeds none.
/// </summary>
/// <remarks>
/// As <c>domain_matcher.cpp</c> does, a file ending in <c>.aa</c> / <c>.aa.gz</c> holds protein query sequences and one ending in <c>.fa</c> /
/// <c>.fna</c> (<c>.gz</c>) DNA query sequences, each turned into a single-sequence model (<c>p7_SingleBuilder</c>, BLOSUM62 or DNA1, gap open 0.1,
/// gap extend 0.4); any other file is a HMMER3 ASCII profile file, amino-acid or nucleotide. Nucleotide models search both strands of the scaffolds
/// untranslated.
/// </remarks>
public sealed class Plan7SpadesDomainMatcher : ISpadesDomainMatcher
{
    // hmmer::HMMSequenceBuilder defaults (common/hmm/hmmfile.hpp)
    private const double QueryGapOpen = 0.1, QueryGapExtend = 0.4;

    private static readonly Plan7ProfileHmm.Plan7SearchOptions Filters = new(true, 0.02, 1e-3, 1e-3, true);

    private readonly IReadOnlyList<Plan7ProfileHmm> _profiles;

    /// <summary>Creates a matcher over parsed or built profiles, searched in the given order.</summary>
    public Plan7SpadesDomainMatcher(IEnumerable<Plan7ProfileHmm> profiles)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        _profiles = profiles.ToList();
        if (_profiles.Count == 0) throw new ArgumentException("At least one profile HMM is needed.", nameof(profiles));
        Models = _profiles.Select(p => new SpadesDomainModel(p.Name, p.Description, p.Length, p.Alphabet != "amino")).ToList();
    }

    /// <inheritdoc/>
    public IReadOnlyList<SpadesDomainModel> Models { get; }

    /// <summary>Reads the profiles of HMMER3 ASCII texts (each may hold several).</summary>
    public static Plan7SpadesDomainMatcher FromTexts(IEnumerable<string> hmmTexts)
    {
        ArgumentNullException.ThrowIfNull(hmmTexts);
        var profiles = new List<Plan7ProfileHmm>();
        foreach (string text in hmmTexts)
        {
            ArgumentNullException.ThrowIfNull(text);
            using var reader = new StringReader(text);
            profiles.AddRange(Plan7ProfileHmm.ParseAll(reader, allowNucleotide: true));
        }

        return new Plan7SpadesDomainMatcher(profiles);
    }

    /// <summary>
    /// Builds the single-sequence models of a query FASTA text (<c>.aa</c>: <paramref name="nucleotide"/> false; <c>.fa</c> / <c>.fna</c>: true), one
    /// per record, named by the first word of its header.
    /// </summary>
    /// <exception cref="FormatException">Not FASTA, or a record that HMMER cannot build a model from (empty, or a character outside the alphabet).</exception>
    public static IReadOnlyList<Plan7ProfileHmm> BuildQueryProfiles(string fastaText, bool nucleotide)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        var profiles = new List<Plan7ProfileHmm>();
        foreach (var (name, sequence) in ReadQueries(fastaText))
        {
            try
            {
                profiles.Add(Plan7ProfileHmm.BuildFromSequence(name, sequence, nucleotide, QueryGapOpen, QueryGapExtend));
            }
            catch (ArgumentException e)
            {
                throw new FormatException($"Query '{name}': {e.Message}", e);
            }
        }

        return profiles;
    }

    /// <summary>
    /// <c>--custom-hmms PATH</c>: a file, or a directory whose files with a name ending in <c>hmm</c>, <c>aa</c>, <c>fa</c> or <c>fna</c> (optionally
    /// <c>.gz</c>) are read (in ordinal name order; the reference takes the file-system order of <c>os.listdir</c>).
    /// </summary>
    public static Plan7SpadesDomainMatcher FromPath(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        List<string> files;
        if (Directory.Exists(path)) files = Directory.GetFiles(path).Where(IsAccepted).OrderBy(f => f, StringComparer.Ordinal).ToList();
        else if (!File.Exists(path)) throw new FileNotFoundException("No such HMM file or directory.", path);
        else files = IsAccepted(path) ? new List<string> { path } : new List<string>();
        if (files.Count == 0) throw new ArgumentException("Custom HMM folder does not contain any HMMs. They should have .hmm or .hmm.gz extension.", nameof(path));

        var profiles = new List<Plan7ProfileHmm>();
        foreach (string file in files)
        {
            using Stream raw = File.OpenRead(file);
            using Stream stream = file.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(raw, CompressionMode.Decompress) : raw;
            using var reader = new StreamReader(stream);
            if (EndsWithAny(file, ".aa", ".aa.gz")) profiles.AddRange(BuildQueryProfiles(reader.ReadToEnd(), nucleotide: false));
            else if (EndsWithAny(file, ".fa", ".fa.gz", ".fna", ".fna.gz")) profiles.AddRange(BuildQueryProfiles(reader.ReadToEnd(), nucleotide: true));
            else profiles.AddRange(Plan7ProfileHmm.ParseAll(reader, allowNucleotide: true));
        }

        return new Plan7SpadesDomainMatcher(profiles);
    }

    // options_parser: the file names spades.py hands to the assembler (no dot is required there)
    private static bool IsAccepted(string file) => EndsWithAny(file, "hmm", "hmm.gz", "aa", "aa.gz", "fa", "fa.gz", "fna", "fna.gz");

    private static bool EndsWithAny(string file, params string[] endings) => endings.Any(e => file.EndsWith(e, StringComparison.Ordinal));

    // esl_sqio FASTA: '>' name description, residues with blanks ignored until the next '>'
    private static IEnumerable<(string Name, string Sequence)> ReadQueries(string text)
    {
        int i = 0;
        while (i < text.Length && char.IsWhiteSpace(text[i])) i++;
        var sequence = new StringBuilder();
        while (i < text.Length)
        {
            if (text[i] != '>') throw new FormatException("A query file must be FASTA: expected '>'.");
            int end = text.IndexOf('\n', i);
            if (end < 0) end = text.Length;
            string header = text.Substring(i + 1, end - i - 1).TrimStart(' ', '\t');
            int length = 0;
            while (length < header.Length && !char.IsWhiteSpace(header[length])) length++;
            if (length == 0) throw new FormatException("A query record has no name.");

            sequence.Clear();
            for (i = end; i < text.Length && text[i] != '>'; i++)
                if (text[i] is not (' ' or '\t' or '\r' or '\n')) sequence.Append(text[i]);
            yield return (header[..length], sequence.ToString());
        }
    }

    /// <inheritdoc/>
    public ISpadesDomainSearch BeginModel(int model) => new ModelSearch(_profiles[model]);

    private sealed class ModelSearch(Plan7ProfileHmm profile) : ISpadesDomainSearch
    {
        private readonly Plan7ProfileHmm.UnreseededSearch _search = new(profile);

        public IReadOnlyList<SpadesDomainHit> Match(IReadOnlyList<string> targets, double z)
        {
            ArgumentNullException.ThrowIfNull(targets);
            var named = targets.Select((t, i) => (Name: i.ToString(CultureInfo.InvariantCulture), Sequence: t)).ToList();
            // --cut_ga; without a GA line p7_pli_NewModelThresholds leaves T = domT = incT = incdomT = 0
            var options = profile.GatheringCutoff is null
                ? new Plan7ProfileHmm.HmmSearchOptions(T: 0, DomT: 0, IncT: 0, IncDomT: 0, Z: z, DomZ: z, Filters: Filters)
                : new Plan7ProfileHmm.HmmSearchOptions(Z: z, DomZ: z, Cutoff: Plan7ProfileHmm.ModelCutoff.Gathering, Filters: Filters);
            return _search.Search(named, options).Hits
                .Where(h => h.Included)
                .Select(h => new SpadesDomainHit(int.Parse(h.Name, CultureInfo.InvariantCulture),
                    h.Domains.Select(d => new SpadesDomainAlignment(d.Hit.AlignmentStart, d.Hit.AlignmentEnd, d.Hit.HmmFrom, d.Hit.HmmTo)).ToList()))
                .ToList();
        }
    }
}
